from contextlib import closing
import glob
import os
import re
import sys
from tempfile import NamedTemporaryFile
from typing import List, Optional, TextIO, Tuple, Union

from CABS.io import logger

_name = "MODELLER"
_PIR_TEMPLATE = "\n".join(
    [
        ">P1;%s",
        "sequence:::::::::",
        "%s",
        "*",
        "",
        ">P1;model_ca",
        "structure:%s:FIRST:@:END:@::::",
        "*",
    ]
)

if sys.platform == "win32":
    _PIR_TEMPLATE = _PIR_TEMPLATE.replace("\n", "\r\n")

try:
    from modeller import *
    from modeller.automodel import *
except ImportError as e:
    logger.exit_program(_name, "MODELLER NOT FOUND")


def ca2all(
    filename: Union[str, TextIO],
    output: Optional[Union[str, TextIO]] = None,
    iterations: int = 1,
    work_dir: str = ".",
    out_mdl: str = os.path.join(os.getcwd(), "output_data", "modeller_output_0.txt"),
    cyclization: Union[bool, List[str]] = False,
    disulfide_bonds: Optional[List[Tuple[int, int]]] = None,
    only_cyclization: bool = False,
):
    """
    Rebuilds ca to all-atom
    """

    old_location = os.getcwd()
    os.chdir(work_dir)

    old_stdout = sys.stdout
    if logger.log_files():
        sys.stdout = open(out_mdl, "w")
    else:
        sys.stdout = open("/dev/null", "w")

    from CABS.config_loader import get_aa_names

    with NamedTemporaryFile(
        mode="w", prefix=".", suffix=".pdb", dir=work_dir, delete=False
    ) as tmp_file:
        pdb = tmp_file.name
        prefix = os.path.basename(pdb).rsplit(".", 1)[0]

        aa_names = get_aa_names()
        aa_names = {v: k for k, v in aa_names.items()}

        atoms = []
        # 3rd group is the chain ID column, widened to [A-Za-z0-9 ] -- was [A-Z ] only,
        # which silently failed to match (and dropped) any ATOM line on a lowercase/
        # digit-ID chain before the MODELLER all-atom rebuild. 2nd group is the 3-letter
        # residue name, correctly uppercase-only, left unchanged.
        pattern = re.compile("ATOM.{9}(.{3}).([A-Z]{3}) ([A-Za-z0-9 ])(.{5}).{27}(.{12}).*")

        with closing(filename) as f:
            for line in f:
                if line.startswith("ENDMDL"):
                    break
                else:
                    match = re.match(pattern, line)
                    if match:
                        if match.groups()[0] == "CA ":
                            atoms.append(match.groups()[1:])
                            tmp_file.write(line)
                        else:
                            if only_cyclization:
                                tmp_file.write(line)

    # Continue processing after temporary file is closed
    try:
        if not len(atoms):
            raise Exception("File %s contains no CA atoms" % filename)

        chains = [atoms[0][1].strip()]
        seq = ""
        chain_length = {}  # Dictionary to store chain name and sequence length
        current_chain = atoms[0][1].strip()
        current_length = 0

        for a in atoms:
            s, c = a[0], a[1].strip()
            if c != current_chain:
                # Update the length of the previous chain
                chain_length[current_chain] = current_length
                current_chain = c
                current_length = 0
                chains.append(c)
                seq += "/"
            seq += aa_names[s]
            current_length += 1

        # Update the last chain
        chain_length[current_chain] = current_length

        # "resnum:chain" as in the input PDB -> index in the Modeller model; Modeller
        # numbers residues continuously across chains, so '1:P' on a 3rd chain is '67:P' there
        res_index = {f"{a[2].strip()}:{a[1].strip()}": i for i, a in enumerate(atoms)}

        pir = prefix + ".pir"
        with open(pir, "w") as f:
            f.write(_PIR_TEMPLATE % (prefix, seq, pdb))

        env = Environ()
        env.patch_default = False
        env.io.atom_files_directory = ["."]

        class MyModel(AllHModel):
            def special_patches(self, aln):
                self.rename_segments(segment_ids=chains)
                if cyclization:
                    for ch_id_full in cyclization:
                        ch_id = ch_id_full[:1]
                        try:
                            ch = self.chains[ch_id]
                        except KeyError:
                            if len(self.chains) == 1:
                                ch = self.chains[0]
                            else:
                                raise
                        self.patch(
                            residue_type="LINK",
                            residues=(
                                ch.residues[len(ch.residues) - 1],
                                ch.residues[0],
                            ),
                        )
                if disulfide_bonds:
                    for bond in disulfide_bonds:
                        missing = [b for b in bond if b not in res_index]
                        if missing:
                            raise KeyError(f"Disulfide residue(s) not found in structure: {', '.join(missing)}")
                        self.patch(
                            residue_type="DISU",
                            residues=(self.residues[res_index[bond[0]]], self.residues[res_index[bond[1]]]),
                        )

            def special_disulfides(self, aln):
                pass

        mdl = MyModel(
            env,
            alnfile=pir,
            knowns="model_ca",
            sequence=prefix,
            assess_methods=assess.DOPE,
        )

        if only_cyclization:
            # No MD annealing for the cyclization/disulfide patch: tested
            # against the crystal reference on real medoids (near-native and
            # far-off alike), refine.very_fast's ~350-iteration 1000K
            # annealing changes backbone and side-chain coordinates
            # substantially (side chains by up to ~14 A) with no measurable
            # accuracy benefit either way, while costing real compute time --
            # md_level=None skips it and still closes the bond correctly
            # (verified: backbone/disulfide bond lengths land within ~0.02 A
            # of ideal covalent geometry either way).
            mdl.md_level = None
        else:
            mdl.md_level = refine.slow
        mdl.auto_align(matrix_file=prefix + ".mat")
        mdl.starting_model = 1
        mdl.ending_model = int(iterations)
        mdl.final_malign3d = True
        mdl.make()

        models = [m for m in mdl.outputs if m["failure"] is None]
        cmp_key = "DOPE score"
        models.sort(key=lambda x: x[cmp_key])
        final = models[0]["name"].rsplit(".", 1)[0] + "_fit.pdb"

        sys.stdout.close()
        sys.stdout = old_stdout

        if output:
            outfile = open(output, "w")
        else:
            outfile = sys.stdout
        with open(final) as f:
            a = iter(atoms)
            current = ch = r = t = nl = None
            for line in f:
                if line.startswith("ATOM"):
                    res = line[21:27]
                    if not current or current != res:
                        current = res
                        ch, r, t = a.__next__()[1:]
                    nl = line[:21] + ch + r + line[27:54] + t
                    if len(line) > 66:
                        nl += line[66:]
                    outfile.write(nl)
                elif line.startswith("TER "):
                    outfile.write(line[:22] + nl[22:27] + "\n")
                else:
                    outfile.write(line)
    finally:
        junk = glob.glob(prefix + "*")
        try:
            for file in junk:
                os.remove(file)
        except OSError as err:
            logger.warning(_name, err)
        finally:
            os.chdir(old_location)


def patch_cyclization_peptide_only(
    complex_pdb: Union[str, TextIO],
    output: str,
    cyclization: Union[bool, List[str]] = False,
    disulfide_bonds: Optional[List[Tuple[str, str]]] = None,
    work_dir: str = ".",
    out_mdl: str = os.path.join(os.getcwd(), "output_data", "modeller_output_0.txt"),
) -> None:
    """
    Patch backbone-cyclization/disulfide bonds by extracting just the
    peptide chain(s) involved, running ca2all's only_cyclization patch on
    that smaller structure alone, then merging the patched peptide back
    into the full complex (receptor atoms unchanged). The LINK/DISU patches
    never touch receptor atoms, and MODELLER's build cost scales with total
    model size, so patching the peptide alone instead of the whole complex
    is both faster and -- per testing against crystal references on real
    medoids -- no less accurate.
    """
    peptide_chains = set()
    if cyclization:
        for c in cyclization:
            peptide_chains.add(c[:1])
    if disulfide_bonds:
        for b1, b2 in disulfide_bonds:
            peptide_chains.add(b1.split(":")[-1][:1])
            peptide_chains.add(b2.split(":")[-1][:1])
    if not peptide_chains:
        raise ValueError(
            "patch_cyclization_peptide_only called with no cyclization/disulfide_bonds"
        )

    f = open(complex_pdb) if isinstance(complex_pdb, str) else complex_pdb
    with closing(f) as fh:
        all_lines = fh.readlines()

    receptor_lines = []
    peptide_lines = []
    for line in all_lines:
        if line.startswith(("ATOM", "HETATM")) and line[21] in peptide_chains:
            peptide_lines.append(line)
        elif line.startswith(("ATOM", "HETATM", "TER")):
            receptor_lines.append(line)
        # other record types (headers, END, ENDMDL, ...) are dropped from
        # both halves; the merged output gets its own TER/END below.

    pep_tmp = NamedTemporaryFile(
        mode="w", prefix=".pep_only_", suffix=".pdb", dir=work_dir, delete=False
    )
    pep_patched_path = pep_tmp.name + "_patched.pdb"
    try:
        pep_tmp.writelines(peptide_lines)
        pep_tmp.write("TER\nEND\n")
        pep_tmp.close()

        ca2all(
            open(pep_tmp.name),
            output=pep_patched_path,
            iterations=1,
            work_dir=work_dir,
            out_mdl=out_mdl,
            cyclization=cyclization,
            disulfide_bonds=disulfide_bonds,
            only_cyclization=True,
        )

        with open(pep_patched_path) as pf:
            patched_peptide_lines = [
                pline for pline in pf if pline.startswith(("ATOM", "HETATM", "TER"))
            ]

        with open(output, "w") as outfile:
            outfile.writelines(receptor_lines)
            outfile.writelines(patched_peptide_lines)
            outfile.write("END\n")
    finally:
        for p in (pep_tmp.name, pep_patched_path):
            if os.path.exists(p):
                os.remove(p)
