"""Core DNA sequence tools, from scratch, standard library only.

All sequences handled by this project are fictional and generated in code.
Nothing here reads a real genome, downloads data, or makes a medical claim.
"""

from __future__ import annotations

from dataclasses import dataclass

VALID_BASES = frozenset("ACGT")
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# Standard genetic code (DNA codons -> one-letter amino acid, * = stop).
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
START_CODON = "ATG"

DEFAULT_ENZYMES: dict[str, str] = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "NotI": "GCGGCCGC",
    "PstI": "CTGCAG",
    "XhoI": "CTCGAG",
}


def normalize(seq: str) -> str:
    """Upper-case a sequence and remove whitespace."""
    return "".join(seq.split()).upper()


def validate(seq: str, *, allow_n: bool = False) -> str:
    """Return the normalized sequence, or raise ValueError if invalid."""
    s = normalize(seq)
    if not s:
        raise ValueError("sequence is empty")
    allowed = VALID_BASES | ({"N"} if allow_n else set())
    bad = sorted(set(s) - allowed)
    if bad:
        raise ValueError(f"invalid base(s) {bad} in sequence")
    return s


def base_counts(seq: str) -> dict[str, int]:
    s = validate(seq, allow_n=True)
    return {b: s.count(b) for b in "ACGTN" if s.count(b)}


def gc_content(seq: str) -> float:
    """Fraction of G+C bases among A/C/G/T bases (N excluded)."""
    s = validate(seq, allow_n=True)
    denom = sum(s.count(b) for b in "ACGT")
    if denom == 0:
        raise ValueError("no A/C/G/T bases in sequence")
    return (s.count("G") + s.count("C")) / denom


def kmer_profile(seq: str, k: int) -> dict[str, int]:
    """Count every k-mer in the sequence (overlapping windows)."""
    s = validate(seq)
    if k < 1:
        raise ValueError("k must be >= 1")
    if k > len(s):
        return {}
    counts: dict[str, int] = {}
    for i in range(len(s) - k + 1):
        kmer = s[i:i + k]
        counts[kmer] = counts.get(kmer, 0) + 1
    return counts


def kmer_frequencies(seq: str, k: int) -> dict[str, float]:
    counts = kmer_profile(seq, k)
    total = sum(counts.values())
    if total == 0:
        return {}
    return {kmer: c / total for kmer, c in sorted(counts.items())}


def reverse_complement(seq: str) -> str:
    s = validate(seq, allow_n=True)
    return s.translate(_COMPLEMENT)[::-1]


def transcribe(seq: str) -> str:
    """DNA -> RNA (T replaced by U)."""
    return validate(seq).replace("T", "U")


def translate(seq: str, frame: int = 0) -> str:
    """Translate a DNA sequence in the given frame (0, 1 or 2).

    Trailing bases that do not form a complete codon are ignored.
    Stop codons are shown as '*'.
    """
    s = validate(seq)
    if frame not in (0, 1, 2):
        raise ValueError("frame must be 0, 1 or 2")
    protein = []
    for i in range(frame, len(s) - 2, 3):
        protein.append(CODON_TABLE[s[i:i + 3]])
    return "".join(protein)


@dataclass(frozen=True)
class ORF:
    strand: str          # '+' or '-'
    frame: int           # 0, 1 or 2 relative to that strand's sequence
    start: int           # 0-based start on the original sequence
    end: int             # 0-based exclusive end on the original sequence
    protein: str         # translated protein, including the final '*'

    @property
    def length_nt(self) -> int:
        return self.end - self.start


def _orfs_on_strand(seq: str, strand: str, min_length_nt: int) -> list[ORF]:
    found: list[ORF] = []
    length = len(seq)
    for frame in (0, 1, 2):
        i = frame
        while i + 3 <= length:
            codon = seq[i:i + 3]
            if codon == START_CODON:
                # Scan forward in frame for the first stop codon.
                j = i
                while j + 3 <= length:
                    if seq[j:j + 3] in STOP_CODONS:
                        end = j + 3
                        if end - i >= min_length_nt:
                            protein = translate(seq[i:end])
                            if strand == "+":
                                found.append(ORF(strand, frame, i, end, protein))
                            else:
                                # Map reverse-complement coordinates back
                                # onto the original sequence.
                                found.append(ORF(strand, frame,
                                                 length - end, length - i,
                                                 protein))
                        break
                    j += 3
            i += 3
    return found


def find_orfs(seq: str, min_length_nt: int = 30) -> list[ORF]:
    """Find open reading frames in all 6 frames.

    An ORF runs from an ATG start codon to the first in-frame stop codon
    (inclusive) and must be at least ``min_length_nt`` nucleotides long.
    Results are sorted by start position, then strand, then frame.
    """
    s = validate(seq)
    if min_length_nt < 6:
        raise ValueError("min_length_nt must be >= 6")
    orfs = _orfs_on_strand(s, "+", min_length_nt)
    orfs += _orfs_on_strand(reverse_complement(s), "-", min_length_nt)
    orfs.sort(key=lambda o: (o.start, o.strand, o.frame, o.end))
    return orfs


def restriction_sites(seq: str,
                      enzymes: dict[str, str] | None = None) -> dict[str, list[int]]:
    """Map each enzyme to the 0-based start positions of its recognition site."""
    s = validate(seq)
    table = DEFAULT_ENZYMES if enzymes is None else enzymes
    result: dict[str, list[int]] = {}
    for name, site in sorted(table.items()):
        site_v = validate(site)
        positions = []
        start = s.find(site_v)
        while start != -1:
            positions.append(start)
            start = s.find(site_v, start + 1)
        result[name] = positions
    return result


def primer_tm(primer: str) -> float:
    """Estimate primer melting temperature in degrees Celsius.

    Wallace rule for primers shorter than 14 nt:
        Tm = 2*(A+T) + 4*(G+C)
    Basic formula for longer primers:
        Tm = 64.9 + 41*(#GC - 16.4) / length
    This is a rough educational estimate, not a lab protocol value.
    """
    s = validate(primer)
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    if len(s) < 14:
        return float(2 * at + 4 * gc)
    return 64.9 + 41.0 * (gc - 16.4) / len(s)
