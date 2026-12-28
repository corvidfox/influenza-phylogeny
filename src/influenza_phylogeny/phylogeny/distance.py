"""
/phylogeny/distance.py

Pairwise distances from aligned nucleotide or protein sequences.

Returns Biopython DistanceMatrix objects. Corrected distances use explicit
substitution assumptions; scoring-matrix distances are not evolutionary
multiple-hit corrections.
"""

from collections.abc import Iterator
from math import log
from typing import Literal, cast

import numpy as np
from numpy.typing import NDArray
from Bio.Seq import Seq
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceMatrix
from Bio.SeqRecord import SeqRecord
from influenza_phylogeny.constants import (
    NUCLEOTIDE_ALPHABET,
    NUCLEOTIDE_AMBIGUITY,
    PROTEIN_ALPHABET,
    PROTEIN_AMBIGUITY,
)


DistanceModel = Literal["identity", "jc69", "k80", "tn93", "poisson", "blosum62", "pam250"]
GapPolicy = Literal["pairwise", "complete", "error"]
SequenceType = Literal["nucleotide", "protein"]


def _corrected_distance(
    first: NDArray[np.str_],
    second: NDArray[np.str_],
    model: DistanceModel,
    frequencies: NDArray[np.float64] | None,
    pair: tuple[str, str],
) -> float:
    """Calculate a corrected distance from canonical retained positions."""
    length = len(first)
    if length == 0:
        raise ValueError(f"No comparable sites for sequence pair {pair!r}.")
    p = float(np.count_nonzero(first != second)) / length
    if model == "identity":
        return p
    if model == "poisson":
        argument = 1.0 - p
        if argument <= 0:
            raise ValueError(f"Poisson distance undefined (saturation) for {pair!r}: p={p:.6g}.")
        return -log(argument)
    if model == "jc69":
        argument = 1.0 - 4.0 * p / 3.0
        if argument <= 0:
            raise ValueError(f"JC69 distance undefined (saturation) for {pair!r}: p={p:.6g}.")
        return -0.75 * log(argument)

    # Nucleotide substitution counts: A<->G, C<->T, and transversions.
    ag = ((first == "A") & (second == "G")) | ((first == "G") & (second == "A"))
    ct = ((first == "C") & (second == "T")) | ((first == "T") & (second == "C"))
    p1 = float(np.count_nonzero(ag)) / length
    p2 = float(np.count_nonzero(ct)) / length
    q = p - p1 - p2
    if model == "k80":
        a = 1.0 - 2.0 * (p1 + p2) - q
        b = 1.0 - 2.0 * q
        if a <= 0 or b <= 0:
            raise ValueError(f"K80 distance undefined (saturation) for {pair!r}: P={p1+p2:.6g}, Q={q:.6g}.")
        return -0.5 * log(a) - 0.25 * log(b)

    if frequencies is None:
        raise ValueError("TN93 requires nucleotide frequencies.")
    a_freq, c_freq, g_freq, t_freq = (float(value) for value in frequencies)
    purines = a_freq + g_freq
    pyrimidines = c_freq + t_freq
    if min(a_freq, c_freq, g_freq, t_freq) <= 0:
        raise ValueError(f"TN93 requires positive A/C/G/T frequencies for {pair!r}.")
    k1 = a_freq * g_freq / purines
    k2 = c_freq * t_freq / pyrimidines
    x1 = 1.0 - p1 / (2.0 * k1) - q / (2.0 * purines)
    x2 = 1.0 - p2 / (2.0 * k2) - q / (2.0 * pyrimidines)
    x3 = 1.0 - q / (2.0 * purines * pyrimidines)
    if min(x1, x2, x3) <= 0:
        raise ValueError(f"TN93 distance undefined (saturation) for {pair!r}: P1={p1:.6g}, P2={p2:.6g}, Q={q:.6g}.")
    coefficient = purines * pyrimidines - k1 * pyrimidines - k2 * purines
    return -2.0 * k1 * log(x1) - 2.0 * k2 * log(x2) - 2.0 * coefficient * log(x3)


def calculate_distances(
    alignment: MultipleSeqAlignment,
    model: DistanceModel = "identity",
    *,
    sequence_type: SequenceType = "nucleotide",
    gap_policy: GapPolicy = "pairwise",
) -> DistanceMatrix:
    """Calculate a symmetric Biopython distance matrix from an MSA.

    ``identity`` is uncorrected p-distance over comparable canonical sites.
    JC69, K80, and TN93 require nucleotide sequences; Poisson requires
    protein sequences. BLOSUM62 and PAM250 delegate to Biopython's scoring
    matrix distances, which do not correct for multiple substitutions.

    ``pairwise`` excludes noncanonical sites for each pair independently.
    ``complete`` excludes columns with noncanonical symbols in any record.
    ``error`` rejects any noncanonical site. Gaps and ambiguity symbols are
    treated as missing under the deletion policies. No comparable sites,
    undefined corrections, and saturation raise ValueError.

    TN93 uses pooled A/C/G/T frequencies from all retained alignment sites
    (after complete deletion, if requested), held constant across pairs.
    These are empirical alignment frequencies, not ML-fitted parameters.
    """
    if not isinstance(alignment, MultipleSeqAlignment):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError("alignment must be a MultipleSeqAlignment.")
    if model not in ("identity", "jc69", "k80", "tn93", "poisson", "blosum62", "pam250"):
        raise ValueError(f"Unsupported distance model: {model!r}.")
    if sequence_type not in ("nucleotide", "protein"):
        raise ValueError(f"Unsupported sequence type: {sequence_type!r}.")
    if gap_policy not in ("pairwise", "complete", "error"):
        raise ValueError(f"Unsupported gap policy: {gap_policy!r}.")
    if model in ("jc69", "k80", "tn93") and sequence_type != "nucleotide":
        raise ValueError(f"{model} requires nucleotide sequences.")
    if model in ("poisson", "blosum62", "pam250") and sequence_type != "protein":
        raise ValueError(f"{model} requires protein sequences.")

    records = list(cast(Iterator[SeqRecord], iter(alignment)))
    if len(records) < 2:
        raise ValueError("Distance calculation requires at least two sequences.")
    names = [record.id for record in records]
    if any(not name or not name.strip() or any(c.isspace() for c in name) for name in names):
        raise ValueError("Alignment contains invalid sequence identifiers.")
    if len(set(names)) != len(names):
        raise ValueError("Alignment contains duplicate sequence identifiers.")
    strings = [str(record.seq).upper() for record in records]
    if not strings[0] or any(len(seq) != len(strings[0]) for seq in strings):
        raise ValueError("Aligned sequences must have equal nonzero lengths.")

    match sequence_type:
        case "nucleotide":
            has_t = any("T" in seq for seq in strings)
            has_u = any("U" in seq for seq in strings)
            if has_t and has_u:
                raise ValueError("Nucleotide alignment mixes thymine (T) and uracil (U).")
            if has_u:
                strings = [seq.replace("U", "T") for seq in strings]
            alphabet = NUCLEOTIDE_ALPHABET - NUCLEOTIDE_AMBIGUITY - {"U"}
        case "protein":
            alphabet = PROTEIN_ALPHABET - PROTEIN_AMBIGUITY
        case _:
            raise ValueError("sequence_type must be 'nucleotide' or 'protein'.")
        
    data: NDArray[np.str_] = np.array([list(seq) for seq in strings], dtype=np.str_)
    valid = np.isin(data, list(alphabet))
    if gap_policy == "error" and not bool(np.all(valid)):
        raise ValueError("Alignment contains gaps or noncanonical residues.")
    if gap_policy == "complete":
        columns = np.all(valid, axis=0)
        data = data[:, columns]
        valid = valid[:, columns]
    if data.shape[1] == 0:
        raise ValueError("No comparable alignment columns remain.")

    if model in ("blosum62", "pam250"):
        calculator = DistanceCalculator(model)

        lower: list[list[float]] = []

        for i, name in enumerate(names):
            row: list[float] = []

            for j in range(i):
                mask = valid[i] & valid[j]

                if not bool(np.any(mask)):
                    raise ValueError(
                        f"No comparable sites for sequence pair "
                        f"{(names[j], name)!r}."
                    )

                first = "".join(data[i, mask])
                second = "".join(data[j, mask])

                pair_alignment = MultipleSeqAlignment(
                    [
                        SeqRecord(Seq(first), id="SEQ_A"),
                        SeqRecord(Seq(second), id="SEQ_B"),
                    ]
                )

                pair_matrix = calculator.get_distance( # pyright: ignore[reportUnknownMemberType]
                    pair_alignment
                )

                row.append(
                    cast(float, pair_matrix["SEQ_A", "SEQ_B"])
                )

            row.append(0.0)
            lower.append(row)

        return DistanceMatrix(names, lower)

    frequencies: NDArray[np.float64] | None = None
    if model == "tn93":
        bases = data[valid]
        frequencies = np.array([np.count_nonzero(bases == base) for base in "ACGT"], dtype=np.float64)
        frequencies /= float(len(bases))

    lower: list[list[float]] = []
    for i, name in enumerate(names):
        row: list[float] = []
        for j in range(i):
            mask = valid[i] & valid[j]
            pair = (cast(str, names[j]), cast(str, name))
            row.append(_corrected_distance(data[i, mask], data[j, mask], model, frequencies, pair))
        row.append(0.0)
        lower.append(row)
    return DistanceMatrix(names, lower)

