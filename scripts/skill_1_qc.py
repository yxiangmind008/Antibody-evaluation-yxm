#!/usr/bin/env python3
"""
Skill 1: Structural Prediction QC & Filtering
Parse AlphaFold3 results, filter by confidence, verify CDR-antigen contacts.

Usage:
    python skill_1_qc.py <af3_results_dir> [--candidates candidates.csv] [--target target.fasta]
                         [--output outputs/valid_structures] [--iptm-cutoff 0.55]
                         [--distance-cutoff 5.0] [--chains A,B,C]

Input:
    - af3_results_dir/: Directory containing AF3 output (PDB files + summary_confidences.json)
    - candidates.csv: Antibody candidate sequences (optional, for tracking)

Output:
    - outputs/valid_structures/: Filtered PDB files passing QC
    - outputs/qc_report.json: Detailed QC report per structure
"""

import argparse
import csv
import json
import math
import shutil
import sys
from pathlib import Path


def parse_summary_confidences(af3_dir):
    """Parse AF3 summary_confidences.json files."""
    af3_path = Path(af3_dir)
    confidences = {}

    # Look for summary_confidences.json
    for conf_file in af3_path.rglob("summary_confidences.json"):
        # Extract job name from parent directory
        job_name = conf_file.parent.name
        try:
            data = json.loads(conf_file.read_text())
            confidences[job_name] = {
                "iptm": data.get("iptm", 0),
                "ptm": data.get("ptm", 0),
                "iptm+ptm": data.get("iptm", 0) + data.get("ptm", 0),
                "has_clash": data.get("chain_pair_clashes", []),
                "directory": str(conf_file.parent),
            }
        except (json.JSONDecodeError, KeyError) as e:
            print(f"[WARNING] Failed to parse {conf_file}: {e}", file=sys.stderr)
            confidences[job_name] = {"iptm": 0, "ptm": 0, "error": str(e),
                                       "directory": str(conf_file.parent)}

    return confidences


def parse_pdb_atoms(pdb_file):
    """Parse ATOM records from PDB, return list of dicts with coordinates."""
    atoms = []
    with open(pdb_file) as f:
        for line in f:
            if not line.startswith("ATOM  ") and not line.startswith("HETATM"):
                continue
            try:
                atom = {
                    "serial": int(line[6:11]),
                    "name": line[12:16].strip(),
                    "alt": line[16].strip(),
                    "resn": line[17:20].strip(),
                    "chain": line[21].strip() or line[21],  # preserve single-space chain IDs
                    "resi": int(line[22:26]),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                    "occ": float(line[54:60]) if line[54:60].strip() else 1.0,
                    "bfac": float(line[60:66]) if line[60:66].strip() else 0.0,
                }
                atoms.append(atom)
            except (ValueError, IndexError):
                continue
    return atoms


def identify_cdr_regions():
    """Return CDR residue number ranges for antibody chains.
    Uses Kabat numbering approximation.
    Note: these are approximate Kabat positions; for VHH/nanobodies or
    non-standard numbering, adjust ranges accordingly."""
    # Kabat CDR definitions (approximate residue numbers)
    cdr_ranges = {
        "CDR-H1": list(range(31, 36)),
        "CDR-H2": list(range(50, 66)),
        "CDR-H3": list(range(95, 103)),
        "CDR-L1": list(range(24, 35)),
        "CDR-L2": list(range(50, 57)),
        "CDR-L3": list(range(89, 98)),
    }
    return cdr_ranges


def get_chain_atoms(atoms, chain_id):
    """Filter atoms by chain ID."""
    return [a for a in atoms if a["chain"] == chain_id]


def calculate_min_distance(atoms1, atoms2):
    """Calculate minimum distance between any two atoms from two sets."""
    min_dist = float('inf')
    for a1 in atoms1:
        for a2 in atoms2:
            dx = a1["x"] - a2["x"]
            dy = a1["y"] - a2["y"]
            dz = a1["z"] - a2["z"]
            dist = math.sqrt(dx*dx + dy*dy + dz*dz)
            if dist < min_dist:
                min_dist = dist
    return min_dist


def get_cdr_atoms(atoms, cdr_ranges, vh_vl_chains):
    """Extract CDR region atoms from VH/VL chains."""
    cdr_atoms = []
    for chain_id in vh_vl_chains:
        chain_atoms = get_chain_atoms(atoms, chain_id)
        for a in chain_atoms:
            for cdr_name, resi_range in cdr_ranges.items():
                if a["resi"] in resi_range:
                    cdr_atoms.append(a)
                    break
    return cdr_atoms


def get_antigen_atoms(atoms, antigen_chains):
    """Extract antigen chain atoms."""
    antigen_atoms = []
    for chain_id in antigen_chains:
        antigen_atoms.extend(get_chain_atoms(atoms, chain_id))
    return antigen_atoms


def check_cdr_antigen_contact(atoms, antibody_chains, antigen_chains, cutoff=5.0):
    """Check if any CDR atom is within cutoff distance of any antigen atom."""
    cdr_ranges = identify_cdr_regions()
    cdr_atoms = get_cdr_atoms(atoms, cdr_ranges, antibody_chains)
    antigen_atoms = get_antigen_atoms(atoms, antigen_chains)

    if not cdr_atoms or not antigen_atoms:
        return False, float('inf')

    min_dist = calculate_min_distance(cdr_atoms, antigen_atoms)
    has_contact = min_dist <= cutoff
    return has_contact, round(min_dist, 2)


def check_framework_binding(atoms, antibody_chains, antigen_chains, cdr_cutoff=5.0):
    """Detect if the binding appears to be framework-mediated rather than CDR-mediated.
    Returns (is_framework_binding, details)"""
    # Get non-CDR antibody atoms (framework)
    cdr_ranges = identify_cdr_regions()
    all_ab_atoms = []
    for chain_id in antibody_chains:
        all_ab_atoms.extend(get_chain_atoms(atoms, chain_id))

    fw_atoms = []
    for a in all_ab_atoms:
        in_cdr = False
        for cdr_name, resi_range in cdr_ranges.items():
            if a["resi"] in resi_range:
                in_cdr = True
                break
        if not in_cdr:
            fw_atoms.append(a)

    antigen_atoms = get_antigen_atoms(atoms, antigen_chains)
    fw_min_dist = calculate_min_distance(fw_atoms, antigen_atoms)

    # Also get CDR min distance for comparison
    cdr_atoms = get_cdr_atoms(atoms, cdr_ranges, antibody_chains)
    cdr_min_dist = calculate_min_distance(cdr_atoms, antigen_atoms)

    # Framework binding if framework is much closer than CDR
    is_fw = fw_min_dist < cdr_min_dist and fw_min_dist < cdr_cutoff + 2
    return is_fw, {
        "cdr_min_distance": round(cdr_min_dist, 2),
        "fw_min_distance": round(fw_min_dist, 2),
    }


def parse_chain_spec(spec):
    """Parse chain specification string like 'A,B,C' into (antibody, antigen) lists."""
    chains = [c.strip() for c in spec.split(",")]
    if len(chains) < 2:
        raise ValueError("Need at least 2 chains: antigen + at least one antibody chain")
    # Default: first chain is antigen, rest are VH/VL
    antigen = [chains[0]]
    antibody = chains[1:]
    return antibody, antigen


def find_pdb_files(af3_dir):
    """Find all PDB files in AF3 results directory."""
    pdb_files = list(Path(af3_dir).rglob("*.pdb"))
    if not pdb_files:
        # Try common AF3 naming patterns
        for pattern in ["*_model_*.pdb", "*ranked_*.pdb", "*seed-*.pdb"]:
            pdb_files.extend(Path(af3_dir).rglob(pattern))
    # Remove duplicates while preserving order
    return list(dict.fromkeys(pdb_files))


def run_qc(pdb_file, confidences, job_name, antibody_chains, antigen_chains,
           iptm_cutoff, dist_cutoff):
    """Run full QC pipeline on a single PDB."""
    result = {
        "pdb_file": str(pdb_file),
        "job_name": job_name,
        "iptm": 0.0,
        "ptm": 0.0,
        "iptm_pass": False,
        "distance_pass": False,
        "framework_binding": False,
        "cdr_min_distance": None,
        "status": "FAIL",
        "reasons": [],
    }

    # Confidence check
    conf = confidences.get(job_name, {})
    result["iptm"] = conf.get("iptm", 0)
    result["ptm"] = conf.get("ptm", 0)
    result["iptm_pass"] = result["iptm"] >= iptm_cutoff
    if not result["iptm_pass"]:
        result["reasons"].append(f"iptm {result['iptm']:.3f} < {iptm_cutoff}")

    # Structural QC
    try:
        atoms = parse_pdb_atoms(pdb_file)
        if not atoms:
            result["reasons"].append("No atoms parsed from PDB")
            return result

        has_contact, min_dist = check_cdr_antigen_contact(
            atoms, antibody_chains, antigen_chains, dist_cutoff
        )
        result["cdr_min_distance"] = min_dist
        result["distance_pass"] = has_contact
        if not has_contact:
            result["reasons"].append(f"CDR-antigen distance {min_dist}A > {dist_cutoff}A")

        is_fw, fw_details = check_framework_binding(
            atoms, antibody_chains, antigen_chains, dist_cutoff
        )
        result["framework_binding"] = is_fw
        if is_fw:
            result["reasons"].append("Framework binding detected (not CDR-mediated)")

    except Exception as e:
        result["reasons"].append(f"Structure parsing error: {e}")

    # Overall status
    if result["iptm_pass"] and result["distance_pass"] and not result["framework_binding"]:
        result["status"] = "PASS"
    return result


def main():
    parser = argparse.ArgumentParser(
        description="QC filter AlphaFold3 structural predictions"
    )
    parser.add_argument("af3_dir", help="Directory with AF3 results")
    parser.add_argument("--candidates", default="inputs/candidates.csv",
                        help="Candidates CSV file")
    parser.add_argument("--target", default="inputs/target.fasta",
                        help="Target FASTA file")
    parser.add_argument("--output", "-o", default="outputs/valid_structures",
                        help="Output directory for valid structures")
    parser.add_argument("--iptm-cutoff", type=float, default=0.55,
                        help="Minimum ipTM threshold (default: 0.55)")
    parser.add_argument("--distance-cutoff", type=float, default=5.0,
                        help="Max CDR-antigen distance in Angstrom (default: 5.0)")
    parser.add_argument("--chains", default="A,B,C",
                        help="Chain specification: antigen,ab1,ab2,... (default: A,B,C)")
    args = parser.parse_args()

    print(f"[Skill 1] Running structural QC on: {args.af3_dir}")
    print(f"  ipTM cutoff: {args.iptm_cutoff}")
    print(f"  Distance cutoff: {args.distance_cutoff}A")

    # Parse chain specification
    try:
        antibody_chains, antigen_chains = parse_chain_spec(args.chains)
        print(f"  Antigen chains: {antigen_chains}")
        print(f"  Antibody chains: {antibody_chains}")
    except ValueError as e:
        print(f"[ERROR] {e}", file=sys.stderr)
        sys.exit(1)

    # Parse AF3 confidences
    confidences = parse_summary_confidences(args.af3_dir)
    print(f"\n  Found {len(confidences)} AF3 jobs")

    # Find PDB files
    pdb_files = find_pdb_files(args.af3_dir)
    print(f"  Found {len(pdb_files)} PDB files")

    if not pdb_files:
        print("[ERROR] No PDB files found. Check AF3 results directory.", file=sys.stderr)
        sys.exit(1)

    # Create output directory
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Run QC on each PDB
    results = []
    passed = 0
    for pdb_file in sorted(pdb_files):
        job_name = pdb_file.parent.name
        result = run_qc(
            pdb_file, confidences, job_name,
            antibody_chains, antigen_chains,
            args.iptm_cutoff, args.distance_cutoff
        )
        results.append(result)

        status_icon = "PASS" if result["status"] == "PASS" else "FAIL"
        print(f"\n  [{status_icon}] {pdb_file.name}")
        print(f"    ipTM: {result['iptm']:.3f} | CDR dist: {result['cdr_min_distance']}A")
        if result["reasons"]:
            for r in result["reasons"]:
                print(f"    -> {r}")

        if result["status"] == "PASS":
            passed += 1
            # Copy passing structure
            dest = out_dir / f"{job_name}_{pdb_file.name}"
            shutil.copy2(pdb_file, dest)

    # Write QC report
    report = {
        "total_structures": len(results),
        "passed": passed,
        "failed": len(results) - passed,
        "iptm_cutoff": args.iptm_cutoff,
        "distance_cutoff": args.distance_cutoff,
        "antigen_chains": antigen_chains,
        "antibody_chains": antibody_chains,
        "results": results,
    }

    report_path = out_dir.parent / "qc_report.json"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w") as f:
        json.dump(report, f, indent=2)

    print(f"\n{'='*50}")
    print(f"QC Summary: {passed}/{len(results)} structures passed")
    print(f"Valid structures saved to: {out_dir}")
    print(f"Report saved to: {report_path}")
    print(f"[Skill 1] QC complete")


if __name__ == "__main__":
    main()
