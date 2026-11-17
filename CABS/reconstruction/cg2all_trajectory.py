import os
import shutil
import subprocess
from pathlib import Path
from typing import Optional, List
import mdtraj as md
from concurrent.futures import ProcessPoolExecutor, as_completed

from CABS.io import logger
from CABS.reconstruction.cg2all import convert_cg_to_all, sync_residues_with_template, sync_residues, minimize_pdb_energy, minimize_bonded_pdb, _strip_hydrogens
from CABS.utils.utils import CG2ALL_REPRESENTATIONS
from CABS.reconstruction.cg2all import _read_calpha_atoms, _write_calpha_sc_segment, _format_cg_pdb_line
from CABS.reconstruction.ca2all import patch_cyclization_peptide_only


def _real_chains_in_pdb(pdb_path, exclude):
    """Chain letters actually present in a PDB file's first model, minus
    `exclude`. Used to find the real peptide chain directly from a
    structure, rather than trusting a chain-ID mapping that can point
    elsewhere (see reconstruct_job_outputs)."""
    chains = []
    seen = set()
    try:
        with open(pdb_path) as f:
            for line in f:
                if line.startswith("ENDMDL"):
                    break
                if line.startswith(("ATOM", "HETATM")):
                    ch = line[21]
                    if ch not in seen:
                        seen.add(ch)
                        chains.append(ch)
    except OSError:
        return []
    return [c for c in chains if c not in exclude]


def _patch_one_frame(args):
    """Per-process worker: patch (+ optionally minimize) one frame.
    Runs in its own OS process, not a thread -- ca2all()'s MODELLER call does
    a process-wide os.chdir() and a global sys.stdout swap, so concurrent
    threads would race on both. Each frame gets its own work_dir subfolder
    since MODELLER's fixed-name output files would otherwise collide across
    concurrent frames sharing one directory."""
    i, frame_lines, cyclization, disulfide_bonds, work_dir, minimize_flag = args
    frame_work_dir = os.path.join(work_dir, f".patch_work_{i}")
    os.makedirs(frame_work_dir, exist_ok=True)
    out_mdl_dir = os.path.join(work_dir, "output_data")
    os.makedirs(out_mdl_dir, exist_ok=True)
    frame_tmp = os.path.join(frame_work_dir, f".patch_frame_{i}.pdb")
    patched_tmp = os.path.join(frame_work_dir, f".patch_frame_{i}_out.pdb")
    error = None
    patched_body = None
    try:
        with open(frame_tmp, "w") as f:
            f.writelines(
                l for l in frame_lines if l.startswith(("ATOM", "HETATM", "TER"))
            )
            f.write("END\n")
        patch_cyclization_peptide_only(
            frame_tmp,
            patched_tmp,
            cyclization=cyclization,
            disulfide_bonds=disulfide_bonds,
            work_dir=frame_work_dir,
            out_mdl=os.path.join(out_mdl_dir, f"modeller_traj_frame_{i}.txt"),
        )
        if minimize_flag:
            minimize_bonded_pdb(
                Path(patched_tmp),
                cyclized_chains=[c[:1] for c in cyclization] if cyclization else None,
            )
        with open(patched_tmp) as f:
            patched_body = [l for l in f if l.startswith(("ATOM", "HETATM", "TER"))]
    except Exception as e:
        error = str(e)
    finally:
        shutil.rmtree(frame_work_dir, ignore_errors=True)
    if patched_body is None:
        patched_body = [l for l in frame_lines if l.startswith(("ATOM", "HETATM", "TER"))]
    return i, patched_body, error


def _patch_cyclization_multimodel(pdb_path, cyclization, disulfide_bonds, work_dir, minimize_flag=True, n_workers=1):
    """Apply patch_cyclization_peptide_only to every MODEL of a multi-model
    all-atom trajectory PDB, in place. One MODELLER call per frame (peptide
    only, no MD annealing -- see patch_cyclization_peptide_only's own
    docstring for why), same patch the medoid path applies, just run across
    every sampled frame instead of only the top-10.

    Each patched frame is then minimized with minimize_bonded_pdb (not the
    generic minimize_pdb_energy) -- the cyclization/disulfide bond this patch
    just introduced isn't a standard AMBER residue template (no OXT at the
    cyclized C-terminus, no inter-residue bond for the ring closure in the
    topology OpenMM infers from sequential adjacency), so the generic
    minimizer's auto template-matching fails on exactly the patched residue
    (confirmed: "No template found for residue ... missing 1 C atom").
    minimize_bonded_pdb adds the missing OXT where it's a real terminus,
    strips it and adds the explicit ring-closing bond where cyclized, and
    forces the correct residue template there -- same fix the medoid path
    already relies on.

    n_workers > 1 parallelizes this per-frame loop across that many
    processes -- the same count --aa-rebuild-workers already sets for the
    external cg2all subprocess."""
    with open(pdb_path) as f:
        lines = f.readlines()

    frames = []
    current = []
    for line in lines:
        if line.startswith("MODEL"):
            current = [line]
        elif line.startswith("ENDMDL"):
            current.append(line)
            frames.append(current)
            current = []
        else:
            current.append(line)
    if not frames and current:  # no MODEL/ENDMDL wrapping at all -- single-frame file
        frames = [current]
    # else: any trailing content after the last ENDMDL (e.g. mdtraj's own
    # trailing "END" line) is leftover in `current` and discarded here --
    # it must NOT replace the already-correctly-split `frames` list.

    n_frames = len(frames)
    tasks = [
        (i, frame_lines, cyclization, disulfide_bonds, work_dir, minimize_flag)
        for i, frame_lines in enumerate(frames)
    ]
    results = [None] * n_frames

    if n_workers and n_workers > 1 and n_frames > 1:
        with ProcessPoolExecutor(max_workers=min(n_workers, n_frames)) as executor:
            for i, patched_body, error in executor.map(_patch_one_frame, tasks):
                if error:
                    logger.warning(
                        module_name="CG2ALL",
                        msg=f"Cyclization patch failed for trajectory frame {i}: {error}. Keeping unpatched frame.",
                    )
                results[i] = patched_body
    else:
        for task in tasks:
            i, patched_body, error = _patch_one_frame(task)
            if error:
                logger.warning(
                    module_name="CG2ALL",
                    msg=f"Cyclization patch failed for trajectory frame {i}: {error}. Keeping unpatched frame.",
                )
            results[i] = patched_body

    patched_frames = []
    for i, patched_body in enumerate(results):
        if n_frames > 1:
            patched_frames.append([f"MODEL     {i + 1:4d}\n"] + patched_body + ["ENDMDL\n"])
        else:
            patched_frames.append(patched_body)

    with open(pdb_path, "w") as f:
        for frame in patched_frames:
            f.writelines(frame)

def _task_wrapper(kwargs):
    """Simple wrapper for parallel execution of convert_cg_to_all."""
    return convert_cg_to_all(**kwargs)


def _write_single_model_cg2all_topology(
    filename: str,
    output_file,
    cg_model: str,
) -> None:
    """Write a single-frame coarse-grained topology for batch DCD reconstruction."""
    models = _read_calpha_atoms(filename)
    if not models:
        raise ValueError("No CA atoms found in coarse-grained model.")

    ca_atoms = models[0]
    # Renumber residues sequentially per-chain and strip insertion codes.
    # Chain IDs are preserved so cg2all can detect chain breaks in multichain structures.
    cur_chain = None
    r_idx = 0
    for atom in ca_atoms:
        if atom["chain"] != cur_chain:
            cur_chain = atom["chain"]
            r_idx = 0
        r_idx += 1
        atom["resnum"] = r_idx
        atom["icode"] = " "

    serial = 1
    if cg_model == "CalphaBasedModel":
        for atom in ca_atoms:
            output_file.write(_format_cg_pdb_line(serial, "CA", atom, atom["coord"]))
            serial += 1
        return

    segment = []
    for atom in ca_atoms:
        if segment and atom["chain"] != segment[-1]["chain"]:
            serial = _write_calpha_sc_segment(output_file, segment, serial)
            segment = []
        segment.append(atom)
    if segment:
        _write_calpha_sc_segment(output_file, segment, serial)


def reconstruct_trajectory(
    topology_pdb: str,
    trajectory_file: str,
    output_dcd: str,
    output_pdb: Optional[str] = None,
    cg_model: str = "CalphaSCModel",
    env_prefix: Optional[str] = None,
    batch_size: Optional[int] = None,
    n_proc: Optional[int] = None,
    device: str = "cpu",
    renumber_flag: bool = False,
    minimize_flag: bool = True,
    cyclization: Optional[List[str]] = None,
    disulfide_bonds: Optional[List[tuple]] = None,
) -> None:
    """
    Reconstructs an entire trajectory in one optimized DCD batch call.
    Automatically handles PDB files by converting them to DCD first if needed.
    """
    temp_dcd = None
    temp_output_pdb = None
    input_traj = trajectory_file
    
    # If input is a PDB, convert to DCD and create matching topology
    if trajectory_file.endswith(".pdb"):
        logger.debug(module_name="CG2ALL", msg=f"Converting multi-model PDB {trajectory_file} to temporary DCD...")
        traj = md.load(trajectory_file)
        if traj.n_frames > 1:
            temp_dcd = trajectory_file.replace(".pdb", "_temp.dcd")
            traj.save_dcd(temp_dcd)
            input_traj = temp_dcd
            
            # Create matching single-frame topology PDB using CABS-native icode-aware writer
            temp_top = trajectory_file.replace(".pdb", "_temp_top.pdb")
            with open(temp_top, "w") as f_top:
                _write_single_model_cg2all_topology(trajectory_file, f_top, cg_model)
            topology_pdb = temp_top
            logger.debug(module_name="CG2ALL", msg=f"Created matching topology PDB: {temp_top}")
    
    if env_prefix:
        mamba_exe = os.environ.get("MAMBA_EXE") or os.path.expanduser("~/.local/bin/micromamba")
        if not os.path.exists(mamba_exe):
            mamba_exe = "micromamba"
        command_parts = [
            mamba_exe, "run", "-p", env_prefix,
            "convert_cg2all"
        ]
    else:
        command_parts = ["convert_cg2all"]

    command_parts.extend([
        "-p", topology_pdb,
        "-d", input_traj,
        "-o", output_dcd,
    ])

    if output_pdb:
        temp_output_pdb = output_pdb.replace(".pdb", "_last_frame.pdb")
        command_parts.extend(["-opdb", temp_output_pdb])

    # Determine dynamic defaults for batch and proc based on hardware
    if n_proc is None or n_proc <= 0:
        # Cap data loading to 4 threads; more than that is usually overkill for I/O
        n_proc = min(4, os.cpu_count() or 1)
    if batch_size is None or batch_size <= 0:
        # Scale compute batching dynamic with hardware
        batch_size = max(1, (os.cpu_count() or 1) // 2)

    command_parts.extend([
        "--cg", cg_model,
        "--batch", str(batch_size),
        "--proc", str(n_proc),
        "--device", "cpu",
        "--fix"
    ])

    logger.info(module_name="CG2ALL", msg=f"Reconstructing: {os.path.basename(trajectory_file)}")
    logger.debug(module_name="CG2ALL", msg=f"Running batch trajectory reconstruction: {' '.join(command_parts)}")
    
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env["OMP_NUM_THREADS"] = str(n_proc)
    env["MKL_NUM_THREADS"] = str(n_proc)
    env["OPENBLAS_NUM_THREADS"] = str(n_proc)
    env["VECLIB_MAXIMUM_THREADS"] = str(n_proc)
    env["NUMEXPR_NUM_THREADS"] = str(n_proc)
    
    try:
        subprocess.run(
            command_parts,
            shell=False,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=env
        )
        
        # Convert the authoritative reconstructed DCD into the final multi-model
        # PDB using the last-frame all-atom PDB only as topology.
        if output_pdb and temp_output_pdb and os.path.exists(output_dcd) and os.path.exists(temp_output_pdb):
            logger.debug(module_name="CG2ALL", msg=f"Converting reconstructed DCD to final PDB: {output_pdb}")
            aa_traj = md.load(output_dcd, top=temp_output_pdb)
            aa_traj.save_pdb(output_pdb)
        # Always synchronize residues and chains from the input coarse-grained trajectory.
        # This ensures that CABS-assigned metadata is preserved in the all-atom reconstruction.
        if output_pdb and os.path.exists(output_pdb):
            logger.debug(module_name="CG2ALL", msg=f"Synchronizing chains and residues for: {output_pdb}")
            sync_residues(
                input_pdb_path=Path(trajectory_file),
                output_pdb_path=Path(output_pdb),
            )

            # Cyclization/disulfide patch, on clean CABS (sequential) numbering --
            # same reason renumbering is deferred below: original-PDB numbering can
            # carry insertion codes that break the patch step's plain-integer
            # residue lookups. One MODELLER call per frame, peptide-only, no MD
            # annealing (see patch_cyclization_peptide_only's docstring).
            patched = bool(cyclization or disulfide_bonds)
            if patched:
                logger.info(
                    module_name="CG2ALL",
                    msg=f"Patching cyclization/disulfide bonds frame-by-frame for: {output_pdb}",
                )
                _patch_cyclization_multimodel(
                    output_pdb, cyclization, disulfide_bonds, os.path.dirname(output_pdb) or ".",
                    minimize_flag=minimize_flag, n_workers=n_proc,
                )

            if minimize_flag and output_pdb and os.path.exists(output_pdb):
                if not patched:
                    # Patched frames are already minimized per-frame above with the
                    # cyclization-aware minimize_bonded_pdb -- the generic
                    # minimize_pdb_energy doesn't know about the ring-closing bond
                    # and fails template-matching on exactly the patched residue.
                    minimize_pdb_energy(Path(output_pdb))
                # Matches the medoid path (convert_cg_to_all): strip the full explicit
                # hydrogen set OpenMM's minimizer adds, back to heavy atoms only.
                _strip_hydrogens(Path(output_pdb))

            # If renumbering to original PDB is requested, perform a second pass with the
            # topology template. start_all.pdb is CABS's own single-model, chain-filtered
            # snapshot -- always saved now, so use it directly rather than the raw original.
            # Deliberately last: after the patch and after minimization, both of which
            # need to run on clean sequential numbering.
            if renumber_flag:
                start_all_path = Path(output_pdb).parent / "start_all.pdb"
                if start_all_path.exists():
                    try:
                        sync_residues_with_template(
                            input_pdb_path=start_all_path,
                            topology_pdb_path=start_all_path,
                            output_pdb_path=Path(output_pdb),
                        )
                    except Exception as e:
                        logger.warning(
                            module_name="CG2ALL",
                            msg=f"Trajectory template-based residue synchronization warning: {e}. Falling back to standard synchronization."
                        )
                        try:
                            sync_residues(
                                input_pdb_path=start_all_path,
                                output_pdb_path=Path(output_pdb),
                            )
                        except Exception as e2:
                            logger.warning(
                                module_name="CG2ALL",
                                msg=f"Fallback trajectory synchronization also failed: {e2}. Keeping default numbering."
                            )
                else:
                    logger.info(
                        module_name="CG2ALL",
                        msg="No start_all.pdb (no input structure); nothing to synchronize, keeping CABS numbering.",
                    )

            if os.path.exists(output_dcd):
                os.remove(output_dcd)
            if os.path.exists(temp_output_pdb):
                os.remove(temp_output_pdb)
            
    except subprocess.CalledProcessError as e:
        logger.critical(module_name="CG2ALL", msg=f"Batch reconstruction failed: {e.stderr}")
        raise Exception("cg2all batch reconstruction failed")
    finally:
        if temp_dcd and os.path.exists(temp_dcd):
            os.remove(temp_dcd)
        if 'temp_top' in locals() and temp_top and os.path.exists(temp_top):
            os.remove(temp_top)
        if temp_output_pdb and os.path.exists(temp_output_pdb):
            os.remove(temp_output_pdb)

def reconstruct_parallel(
    input_files: List[str],
    output_dir: str,
    workers: int = 4,
    env_prefix: Optional[str] = None,
    cg_model: str = "CalphaBasedModel",
    renumber: bool = False,
    work_dir: str = ".",
    minimize: bool = True,
) -> None:
    """
    Parallel batch processor for individual PDB files (clusters or replicas).
    """
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    tasks = []
    for i, input_file in enumerate(input_files):
        out_name = Path(input_file).name
        tasks.append({
            "filename": input_file,
            "work_dir": work_dir,
            "iter": i,
            "renumber_flag": renumber,
            "env_prefix": env_prefix,
            "output_filename": out_name,
            "cg2all_representation": cg_model,
            "minimize_flag": minimize,
        })

    logger.info(module_name="CG2ALL", msg=f"Launching {len(tasks)} parallel reconstruction tasks with {workers} workers.")
    
    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(_task_wrapper, task): task for task in tasks}
        for future in as_completed(futures):
            try:
                future.result()
            except Exception as e:
                task = futures[future]
                logger.warning(module_name="CG2ALL", msg=f"Task {task['filename']} failed: {e}")

def reconstruct_job_outputs(job, output_folder: str) -> None:
    """
    Orchestrates parallel all-atom reconstruction for Clusters and Trajectories.
    This function scans the output folder for saved CA models and triggers reconstruction.
    """
    if job.aa_method != "cg2all":
        return
    
    import glob
    mode = str(job.aa_rebuild).upper()
    minimize_flag = (getattr(job, "aa_minimize", None) is True)

    # Same mapped cyclization/disulfide specs job.save_models() uses, for the
    # trajectory-reconstruction patch step below (only the trajectory path,
    # not cluster reconstruction -- not part of what's been tested/decided).
    mapped_cyclization = None
    mapped_disulfides = None
    if getattr(job, "cyclization", None):
        mapped_cyclization = [job.initial_complex.map_user_chain(c) for c in job.cyclization]
    if getattr(job, "disulfide_bonds", None):
        mapped_disulfides = [
            (job.initial_complex.map_user_residue(b1), job.initial_complex.map_user_residue(b2))
            for b1, b2 in job.disulfide_bonds
        ]

    if mapped_cyclization or mapped_disulfides:
        topology_for_check = os.path.join(output_folder, "model_0.pdb")
        if not os.path.exists(topology_for_check):
            topology_for_check = os.path.join(output_folder, "start.pdb")
        receptor_chains = set(str(job.input_protein).split(":")[1]) if ":" in str(job.input_protein) else set()
        # In structure order, so index 0 is PEP1's real chain, index 1 is
        # PEP2's, etc. -- matches the order job.save_models()'s own
        # peptide_chains.append() builds (one real docking run can place
        # more than one peptide, so a single blanket chain substitution
        # would be wrong whenever there's more than one).
        real_peptide_chains = _real_chains_in_pdb(topology_for_check, exclude=receptor_chains)

        def _pep_index(user_chain):
            # user_chain like "PEP1", "PEP2" -- 0-based index, or None if it
            # isn't a PEPn-style label at all (e.g. already a plain chain id).
            if user_chain.startswith("PEP"):
                try:
                    return int(user_chain[3:]) - 1
                except ValueError:
                    return None
            return None

        def _real_chain_for(user_chain, mapped_ch):
            # job.initial_complex.map_user_chain() resolves PEP1/PEP2 via
            # self.peptides[idx][0].chid -- the chain of whatever peptide is
            # currently held by initial_complex. With --load-cabs-files AND
            # --peptide together, initial_complex is a throwaway freshly-built
            # complex (a new, randomly-placed synthetic peptide, built only to
            # satisfy setup validation) -- its chain letter has no relation to
            # the real loaded trajectory's own chain, so the mapping above can
            # point at a chain that doesn't exist in the structure being
            # reconstructed. Correct it from the real file, matched by the
            # PEPn index rather than assumed to be the only peptide present.
            idx = _pep_index(user_chain)
            if idx is not None and 0 <= idx < len(real_peptide_chains):
                real_ch = real_peptide_chains[idx]
                if real_ch != mapped_ch:
                    return real_ch, True
            return mapped_ch, False

        changed = False
        if mapped_cyclization:
            fixed = []
            for user_chain, mapped in zip(job.cyclization, mapped_cyclization):
                real_ch, did_change = _real_chain_for(user_chain, mapped[:1])
                changed = changed or did_change
                fixed.append(real_ch + mapped[1:])
            mapped_cyclization = fixed
        if mapped_disulfides:
            def _fix_residue(mapped_b, orig_b):
                num, ch = mapped_b.split(":", 1)
                _, orig_ch = orig_b.split(":", 1)
                real_ch, did_change = _real_chain_for(orig_ch, ch)
                return f"{num}:{real_ch}", did_change

            fixed_d = []
            for (b1, b2), (orig1, orig2) in zip(mapped_disulfides, job.disulfide_bonds):
                f1, c1 = _fix_residue(b1, orig1)
                f2, c2 = _fix_residue(b2, orig2)
                changed = changed or c1 or c2
                fixed_d.append((f1, f2))
            mapped_disulfides = fixed_d
        if changed:
            logger.warning(
                module_name="CG2ALL",
                msg="Cyclization/disulfide chain mapping didn't match the structure's real "
                f"peptide chain(s) {real_peptide_chains} -- corrected per-peptide.",
            )

    # 1. Parallel Cluster Reconstruction (DCD Native Path) (Mode C or A)
    # Map internal CABS representation names to cg2all ones
    # Resolve representation to cg2all-native name
    cg_model = CG2ALL_REPRESENTATIONS.get(job.cg2all_representation, "CalphaSCModel")

    if "C" in mode or "A" in mode:
        # Scan for cluster files saved by job.save_models()
        cluster_files = sorted(
            path
            for path in glob.glob(os.path.join(output_folder, "cluster_*.pdb"))
            if "_all_atom" not in Path(path).stem
        )
        
        if cluster_files:
            logger.info(module_name="CG2ALL", msg=f"Launching batch reconstruction for {len(cluster_files)} clusters...")
            for cluster_file in cluster_files:
                cluster_path = Path(cluster_file)
                batch_name = cluster_path.stem
                out_dcd = os.path.join(output_folder, f"{batch_name}_all_atom.dcd")
                out_pdb = os.path.join(output_folder, f"{batch_name}_all_atom.pdb")
                
                # Use the cluster file itself as its own topology for the batch run
                reconstruct_trajectory(
                    topology_pdb=cluster_file,
                    trajectory_file=cluster_file,
                    output_dcd=out_dcd,
                    output_pdb=out_pdb,
                    cg_model=cg_model,
                    env_prefix=job.cg2all_env_prefix,
                    batch_size=getattr(job, "batch_size", None),
                    n_proc=getattr(job, "aa_rebuild_workers", None),
                    renumber_flag=job.renumber,
                    minimize_flag=minimize_flag,
                    cyclization=mapped_cyclization,
                    disulfide_bonds=mapped_disulfides,
                )

    # 2. Parallel Trajectory Reconstruction (DCD Native Path) (Mode T or A)
    if "T" in mode or "A" in mode:
        # Scan for replica files saved by job.save_models()
        replica_files = sorted(
            path
            for path in glob.glob(os.path.join(output_folder, "replica_*.pdb"))
            if "_all_atom" not in Path(path).stem
        )
        # Also check for single-replica naming
        if not replica_files:
            if os.path.exists(os.path.join(output_folder, "replica.pdb")):
                replica_files = [os.path.join(output_folder, "replica.pdb")]
        
        if replica_files:
            logger.info(module_name="CG2ALL", msg=f"Launching batch reconstruction for {len(replica_files)} trajectories...")
            for replica_file in replica_files:
                replica_path = Path(replica_file)
                batch_name = replica_path.stem
                out_dcd = os.path.join(output_folder, f"{batch_name}_all_atom.dcd")
                out_pdb = os.path.join(output_folder, f"{batch_name}_all_atom.pdb")
                
                # Use Medoid 0 as a stable single-model topology for the DCD
                topology_pdb = os.path.join(output_folder, "model_0.pdb")
                if not os.path.exists(topology_pdb):
                     # Fallback to start.pdb if medoids were not built
                     topology_pdb = os.path.join(output_folder, "start.pdb")
                
                reconstruct_trajectory(
                    topology_pdb=topology_pdb,
                    trajectory_file=str(replica_path),
                    output_dcd=out_dcd,
                    output_pdb=out_pdb,
                    cg_model=cg_model,
                    env_prefix=job.cg2all_env_prefix,
                    batch_size=getattr(job, "batch_size", None),
                    n_proc=getattr(job, "aa_rebuild_workers", None),
                    renumber_flag=job.renumber,
                    minimize_flag=minimize_flag,
                    cyclization=mapped_cyclization,
                    disulfide_bonds=mapped_disulfides,
                )
