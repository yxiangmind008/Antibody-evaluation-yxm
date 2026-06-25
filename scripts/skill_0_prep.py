#!/usr/bin/env python3
"""
Skill 0: Target Sequence Preprocessing
Scan target FASTA for N-glycosylation sites and calculate physicochemical properties.

Usage:
    python skill_0_prep.py <target_fasta> [--output target_info.json]

Output (JSON):
    {
        "sequence": "MKWV...",
        "length": 412,
        "n_glycosylation_sites": [{"position": 82, "motif": "NATS", "context": "...VYNATSK..."}],
        "molecular_weight": 45231.5,
        "isoelectric_point": 6.82,
        "hydrophobicity": -0.35,
        "disulfide_bonds": [{"start": 24, "end": 65}],
        "cysteine_count": 12,
        "warnings": []
    }
"""

import argparse
import json
import math
import re
import sys
from pathlib import Path


# Amino acid properties
AA_WEIGHTS = {
    "A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16,
    "E": 147.13, "Q": 146.15, "G": 75.07, "H": 155.16, "I": 131.17,
    "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13,
    "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
}

# pKa values for pI calculation (Bjellqvist scale)
PKA_NTERM = {"A": 7.5, "M": 7.0, "S": 6.93, "P": 8.36, "T": 6.82,
             "V": 7.44, "E": 7.7}
PKA_CTERM = 3.55
PKA_SIDECHAINS = {
    "C": 8.18, "D": 3.65, "E": 4.25, "H": 5.97,
    "K": 10.53, "R": 12.48, "Y": 10.07,
}

# Kyte-Doolittle hydrophobicity scale
HYDRO_SCALE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "E": -3.5, "Q": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def parse_fasta(filepath):
    """Parse FASTA file, return (header, sequence) tuple."""
    lines = Path(filepath).read_text().strip().split("\n")
    header = lines[0].lstrip(">").strip()
    seq = "".join(line.strip() for line in lines[1:] if not line.startswith(">"))
    seq = seq.upper()
    valid = set(AA_WEIGHTS.keys())
    filtered = "".join(aa for aa in seq if aa in valid)
    if len(filtered) != len(seq):
        invalid = set(seq) - valid
        print(f"[WARNING] Removed invalid characters: {invalid}", file=sys.stderr)
    return header, filtered


def find_n_glycosylation_sites(sequence):
    """Find N-glycosylation motifs: N-X-S/T where X != P."""
    pattern = re.compile(r'N[^P][ST]')
    sites = []
    for match in pattern.finditer(sequence):
        pos = match.start()
        motif = sequence[pos:pos+3]
        start = max(0, pos-5)
        end = min(len(sequence), pos+8)
        context = sequence[start:end]
        sites.append({
            "position": pos + 1,  # 1-based
            "motif": motif,
            "context": context,
            "note": "Potential N-glycosylation - avoid CDR/antigen binding site overlap"
        })
    return sites


def find_o_glycosylation_sites(sequence):
    """Find O-glycosylation motifs: S/T-rich regions, proline-adjacent."""
    # Simple pattern: S/T followed by P (common O-glycosylation signal)
    pattern = re.compile(r'[ST]P')
    sites = []
    for match in pattern.finditer(sequence):
        pos = match.start()
        sites.append({
            "position": pos + 1,
            "motif": sequence[pos:pos+2],
            "type": "O-glycosylation (mucin-type)"
        })
    return sites


def calculate_molecular_weight(sequence):
    """Calculate approximate molecular weight in Da."""
    weight = 18.015  # water
    for aa in sequence:
        weight += AA_WEIGHTS.get(aa, 110)
    return round(weight, 2)


def calculate_isoelectric_point(sequence):
    """Calculate approximate pI using Bjellqvist method."""
    nterm = sequence[0] if sequence else "A"
    pka_n = PKA_NTERM.get(nterm, 7.5)
    pka_c = PKA_CTERM

    charges = []
    for aa, pka in PKA_SIDECHAINS.items():
        count = sequence.count(aa)
        for _ in range(count):
            charges.append((aa, pka))

    def net_charge(ph):
        charge = 0.0
        # N-terminus
        charge += 1.0 / (1.0 + 10 ** (ph - pka_n))
        # C-terminus
        charge -= 1.0 / (1.0 + 10 ** (pka_c - ph))
        # Side chains
        for aa, pka in charges:
            if aa in ("K", "R", "H"):
                charge += 1.0 / (1.0 + 10 ** (ph - pka))
            else:
                charge -= 1.0 / (1.0 + 10 ** (pka - ph))
        return charge

    # Binary search for pI
    lo, hi = 2.0, 12.0
    for _ in range(50):
        mid = (lo + hi) / 2.0
        if net_charge(mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2.0, 2)


def calculate_hydrophobicity(sequence):
    """Calculate average Kyte-Doolittle hydrophobicity."""
    if not sequence:
        return 0.0
    total = sum(HYDRO_SCALE.get(aa, 0) for aa in sequence)
    return round(total / len(sequence), 3)


def predict_disulfide_bonds(sequence):
    """Predict disulfide bonds based on cysteine proximity patterns.
    Note: This is a heuristic prediction only."""
    cys_positions = [i+1 for i, aa in enumerate(sequence) if aa == "C"]
    bonds = []
    # Simple pairing: pair cysteines in order if they're within reasonable distance
    i = 0
    while i < len(cys_positions) - 1:
        c1, c2 = cys_positions[i], cys_positions[i+1]
        dist = abs(c2 - c1)
        if 10 <= dist <= 200:  # typical range for disulfide bonds
            bonds.append({"start": c1, "end": c2, "span": dist})
            i += 2
        else:
            i += 1
    return bonds, len(cys_positions)


def generate_warnings(sites, sequence):
    """Generate warnings for antibody design considerations."""
    warnings = []
    if len(sites) > 5:
        warnings.append(f"High glycosylation density ({len(sites)} sites) - may affect epitope accessibility")
    if len(sequence) < 50:
        warnings.append("Short sequence - verify if this is a complete ectodomain")
    if len(sequence) > 1000:
        warnings.append("Very long sequence - consider using only the ectodomain for prediction")
    return warnings


def main():
    parser = argparse.ArgumentParser(
        description="Preprocess target FASTA for antibody evaluation"
    )
    parser.add_argument("fasta", help="Input target FASTA file")
    parser.add_argument("--output", "-o", default="target_info.json",
                        help="Output JSON file (default: target_info.json)")
    args = parser.parse_args()

    print(f"[Skill 0] Processing target: {args.fasta}")

    header, sequence = parse_fasta(args.fasta)
    print(f"  Header: {header}")
    print(f"  Length: {len(sequence)} aa")

    n_sites = find_n_glycosylation_sites(sequence)
    o_sites = find_o_glycosylation_sites(sequence)
    mw = calculate_molecular_weight(sequence)
    pi = calculate_isoelectric_point(sequence)
    hydro = calculate_hydrophobicity(sequence)
    disulfides, cys_count = predict_disulfide_bonds(sequence)
    warnings = generate_warnings(n_sites, sequence)

    result = {
        "header": header,
        "sequence": sequence,
        "length": len(sequence),
        "n_glycosylation_sites": n_sites,
        "o_glycosylation_sites": o_sites,
        "molecular_weight": mw,
        "isoelectric_point": pi,
        "hydrophobicity": hydro,
        "disulfide_bonds": disulfides,
        "cysteine_count": cys_count,
        "warnings": warnings,
    }

    # Write output
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2)

    # Console report
    print(f"\n  N-glycosylation sites: {len(n_sites)}")
    for site in n_sites:
        print(f"    - Pos {site['position']}: {site['motif']} ({site['context']})")
    print(f"  O-glycosylation sites: {len(o_sites)}")
    for site in o_sites[:10]:  # cap display at 10
        print(f"    - Pos {site['position']}: {site['motif']} ({site['type']})")
    if len(o_sites) > 10:
        print(f"    ... and {len(o_sites) - 10} more")
    print(f"  Molecular weight: {mw} Da")
    print(f"  Isoelectric point: {pi}")
    print(f"  Hydrophobicity: {hydro}")
    print(f"  Cysteines: {cys_count} (predicted {len(disulfides)} disulfide bonds)")
    if warnings:
        print(f"\n  Warnings:")
        for w in warnings:
            print(f"    ! {w}")
    print(f"\n[Skill 0] Output saved to: {out_path}")


if __name__ == "__main__":
    main()
