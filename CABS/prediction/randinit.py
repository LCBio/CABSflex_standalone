"""
Random initial structure generator with type annotations.
"""

from typing import Union

from CABS.structures.atom import Atoms


class RandomInitialStructure(Atoms):
    """
    Random initial structure generator.

    This class tries to build initial random structure from the source variable.
    Source can be SEQUENCE, SEQUENCE:SECONDARY or filename.
    """

    def __init__(self, source: Union[str, bytes]) -> None:
        """
        Initialize random initial structure.

        Arguments:
            source: sequence string, sequence with secondary structure, or filename
        """
        try:
            # try reading from file
            with open(source, "rb") as f:
                source = f.read().decode("utf-8")
        except (OSError, TypeError, UnicodeDecodeError):
            # source is considered string from now on
            if isinstance(source, bytes):
                source = source.decode("utf-8")

        source = source.replace(" ", "").replace("\n", "").upper()

        self.has_ss = ":" in source
        self.seq = source.split(":")[0]

        super().__init__(source)
        self.change_chid("X", "A")

    @property
    def pdb(self) -> str:
        """Generate PDB string for random conformation."""
        return self.random_conformation()
