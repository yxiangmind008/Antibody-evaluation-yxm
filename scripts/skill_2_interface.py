#!/usr/bin/env python3
"""
Skill 2: Interface Scoring with PRODIGY & PLIP
Calculate binding affinity and extract interaction features from PDB complexes.

Usage:
    python skill_2_interface.py <valid_structures_dir> [--chains A,B,C]
                               [--output temp/scores.csv] [--prodigy-path prodigy]
                               [--plip-path plipcmd.py]

Dependencies:
    - PRODIGY: pip install prodigy-prot
    - PLIP: pip install plip
    - OpenBabel (for PLIP): conda install -c conda-forge openbabel

Output CSV columns:
    structure, prodigy_dG, prodigy_Kd, plip_hbonds, plip_salt_bridges,
    plip_hydrophobic, plip_pi_stacking, plip_pi_cation, total_interactions,
    interface_area, interface_residues_ab, interface_residues_ag
"""

import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def run_prodigy(pdb_file, antibody_chains, antigen_chains, prodigy_cmd="prodigy"):
    """Run PRODIGY to predict binding affinity."""
    cmd = [
        prodigy_cmd, str(pdb_file),
        "--selection", ",".join(antibody_chains), ",".join(antigen_chains)
    ]

    result = {
        "dg": None,
        "kd": None,
        "success": False,
        "error": None,
    }

    try:
        output = subprocess.run(
            cmd, capture_output=True, text=True, timeout=120
        )
        if output.returncode != 0:
            result["error"] = f"PRODIGY exit code {output.returncode}: {output.stderr}"
            return result

        # Parse PRODIGY output
        text = output.stdout + output.stderr
        dg_match = re.search(r'predicted\s+\S+\s+([\-\d\.]+)\s+kcal/mol', text, re.IGNORECASE)
        kd_match = re.search(r'Kd\s*=\s*([\d\.e\-]+)\s*M', text, re.IGNORECASE)

        if dg_match:
            result["dg"] = float(dg_match.group(1))
        if kd_match:
            result["kd"] = float(kd_match.group(1))

        result["success"] = result["dg"] is not None
        if not result["success"]:
            result["error"] = "Could not parse PRODIGY output"

    except FileNotFoundError:
        result["error"] = f"PRODIGY not found at '{prodigy_cmd}'. Install: pip install prodigy-prot"
    except subprocess.TimeoutExpired:
        result["error"] = "PRODIGY timeout (>120s)"
    except Exception as e:
        result["error"] = str(e)

    return result


def parse_plip_txt(plip_txt_file):
    """Parse PLIP text output for interaction counts."""
    interactions = {
        "hydrogen_bonds": 0,
        "salt_bridges": 0,
        "hydrophobic": 0,
        "pi_stacking": 0,
        "pi_cation": 0,
        "halogen_bonds": 0,
        "water_bridges": 0,
        "metal_complexes": 0,
    }

    try:
        text = Path(plip_txt_file).read_text()
    except FileNotFoundError:
        return interactions

    # Count interactions from PLIP text output
    patterns = {
        "hydrogen_bonds": r'Hydrogen Bonds.*?:\s*(\d+)',
        "salt_bridges": r'Salt Bridges.*?:\s*(\d+)',
        "hydrophobic": r'Hydrophobic Interactions.*?:\s*(\d+)',
        "pi_stacking": r'Pi-Stacking.*?:\s*(\d+)',
        "pi_cation": r'Pi-Cation Interactions.*?:\s*(\d+)',
        "halogen_bonds": r'Halogen Bonds.*?:\s*(\d+)',
        "water_bridges": r'Water Bridges.*?:\s*(\d+)',
        "metal_complexes": r'Metal Complexes.*?:\s*(\d+)',
    }

    for key, pattern in patterns.items():
        matches = re.findall(pattern, text, re.IGNORECASE)
        if matches:
            interactions[key] = sum(int(m) for m in matches)

    return interactions


def parse_plip_xml(plip_xml_file):
    """Parse PLIP XML output for detailed interaction data."""
    interactions = {
        "hydrogen_bonds": 0,
        "salt_bridges": 0,
        "hydrophobic": 0,
        "pi_stacking": 0,
        "pi_cation": 0,
    }
    interface_residues_ab = set()
    interface_residues_ag = set()

    try:
        import xml.etree.ElementTree as ET
        tree = ET.parse(plip_xml_file)
        root = tree.getroot()

        for interaction_type in ["hydrogen_bonds", "salt_bridges", "hydrophobic_interactions",
                                 "pi_stacks", "pi_cation_interactions"]:
            section = root.find(f".//{interaction_type}")
            if section is not None:
                key = interaction_type.replace("_interactions", "").replace("_stacks", "_stacking")
                interactions[key] = len(section.findall("*"))

                for item in section:
                    restype = item.get("restype_lig", "UNK")
                    resnr = item.get("resnr_lig", "0")
                    interface_residues_ab.add(f"{restype}{resnr}")

                    restype_r = item.get("restype_rec", "UNK")
                    resnr_r = item.get("resnr_rec", "0")
                    interface_residues_ag.add(f"{restype_r}{resnr_r}")

    except ImportError:
        pass
    except Exception:
        pass

    return interactions, interface_residues_ab, interface_residues_ag


def run_plip(pdb_file, out_dir, plip_cmd="plipcmd.py"):
    """Run PLIP to analyze protein-protein interactions."""
    result = {
        "interactions": {},
        "interface_residues_ab": set(),
        "interface_residues_ag": set(),
        "success": False,
        "error": None,
    }

    try:
        cmd = [
            "python", plip_cmd,
            "-f", str(pdb_file),
            "-o", str(out_dir),
            "--txt",
            "-x",  # XML output too
        ]
        output = subprocess.run(
            cmd, capture_output=True, text=True, timeout=180
        )

        if output.returncode != 0:
            result["error"] = f"PLIP exit code {output.returncode}: {output.stderr[:500]}"
            return result

        # Find output files
        pdb_stem = Path(pdb_file).stem
        txt_file = Path(out_dir) / f"report_{pdb_stem}.txt"
        xml_file = Path(out_dir) / f"report_{pdb_stem}.xml"

        # Try XML first (more detailed)
        if xml_file.exists():
            interactions, res_ab, res_ag = parse_plip_xml(xml_file)
            result["interactions"] = interactions
            result["interface_residues_ab"] = res_ab
            result["interface_residues_ag"] = res_ag
            result["success"] = True
        elif txt_file.exists():
            result["interactions"] = parse_plip_txt(txt_file)
            result["success"] = True
        else:
            result["error"] = "PLIP output files not found"

    except FileNotFoundError:
        result["error"] = f"PLIP not found at '{plip_cmd}'. Install: pip install plip"
    except subprocess.TimeoutExpired:
        result["error"] = "PLIP timeout (>180s)"
    except Exception as e:
        result["error"] = str(e)

    return result


def calculate_interface_area(pdb_file):
    """Estimate solvent accessible surface area (SASA) of the complex.
    Uses FreeSASA if available; returns total area (interface area requires
    separate calculations for complex vs unbound chains).

    Returns:
        Total SASA in Å², or None if FreeSASA is not installed.
    """
    try:
        import freesasa
        structure = freesasa.Structure(str(pdb_file))
        result = freesasa.calc(structure)
        total_area = result.totalArea()
        return round(total_area, 2)
    except ImportError:
        return None


def process_structure(pdb_file, antibody_chains, antigen_chains,
                      prodigy_cmd, plip_cmd, plip_out_dir):
    """Process a single PDB structure with PRODIGY and PLIP."""
    print(f"\n  Processing: {pdb_file.name}")

    # PRODIGY
    prodigy_result = run_prodigy(pdb_file, antibody_chains, antigen_chains, prodigy_cmd)
    if prodigy_result["success"]:
        print(f"    PRODIGY: dG = {prodigy_result['dg']:.2f} kcal/mol")
    else:
        print(f"    PRODIGY: FAILED - {prodigy_result.get('error', 'unknown')}")

    # PLIP
    plip_result = run_plip(pdb_file, plip_out_dir, plip_cmd)
    if plip_result["success"]:
        ints = plip_result["interactions"]
        total = sum(ints.values())
        print(f"    PLIP: {total} total interactions")
        print(f"      H-bonds: {ints.get('hydrogen_bonds', 0)}, "
              f"Salt bridges: {ints.get('salt_bridges', 0)}, "
              f"Hydrophobic: {ints.get('hydrophobic', 0)}")
    else:
        print(f"    PLIP: FAILED - {plip_result.get('error', 'unknown')}")

    # Interface area
    area = calculate_interface_area(pdb_file)

    return {
        "structure": pdb_file.name,
        "prodigy_dG": prodigy_result.get("dg"),
        "prodigy_Kd": prodigy_result.get("kd"),
        "prodigy_success": prodigy_result["success"],
        **{f"plip_{k}": v for k, v in plip_result.get("interactions", {}).items()},
        "plip_success": plip_result["success"],
        "interface_area": area,
        "interface_residues_ab": len(plip_result.get("interface_residues_ab", set())),
        "interface_residues_ag": len(plip_result.get("interface_residues_ag", set())),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Score antibody-antigen interfaces with PRODIGY and PLIP"
    )
    parser.add_argument("structures_dir", help="Directory with validated PDB structures")
    parser.add_argument("--chains", default="A,B,C",
                        help="Chain specification: antigen,ab1,ab2,...")
    parser.add_argument("--output", "-o", default="temp/scores.csv",
                        help="Output CSV file")
    parser.add_argument("--prodigy-path", default="prodigy",
                        help="Path to PRODIGY executable")
    parser.add_argument("--plip-path", default="plipcmd.py",
                        help="Path to PLIP command")
    parser.add_argument("--plip-out", default="temp/plip_results",
                        help="Directory for PLIP output files")
    args = parser.parse_args()

    print(f"[Skill 2] Interface scoring on: {args.structures_dir}")

    # Parse chains
    chains = [c.strip() for c in args.chains.split(",")]
    antigen_chains = [chains[0]]
    antibody_chains = chains[1:]
    print(f"  Antigen: {antigen_chains}, Antibody: {antibody_chains}")

    # Create output directories
    plip_out = Path(args.plip_out)
    plip_out.mkdir(parents=True, exist_ok=True)
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # Find PDB files
    pdb_files = sorted(Path(args.structures_dir).glob("*.pdb"))
    print(f"  Found {len(pdb_files)} PDB files")

    if not pdb_files:
        print("[WARNING] No PDB files found", file=sys.stderr)
        sys.exit(0)

    # Process each structure
    all_scores = []
    for pdb_file in pdb_files:
        scores = process_structure(
            pdb_file, antibody_chains, antigen_chains,
            args.prodigy_path, args.plip_path, plip_out
        )
        all_scores.append(scores)

    # Calculate composite scores
    for s in all_scores:
        total = sum(v for k, v in s.items()
                    if k.startswith("plip_") and k != "plip_success"
                    and isinstance(v, (int, float)))
        s["total_interactions"] = total

    # Write CSV
    if all_scores:
        fieldnames = [
            "structure", "prodigy_dG", "prodigy_Kd", "prodigy_success",
            "plip_hydrogen_bonds", "plip_salt_bridges", "plip_hydrophobic",
            "plip_pi_stacking", "plip_pi_cation", "plip_halogen_bonds",
            "plip_water_bridges", "plip_metal_complexes",
            "total_interactions", "plip_success",
            "interface_area", "interface_residues_ab", "interface_residues_ag",
        ]
        with open(out_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(all_scores)

    print(f"\n[Skill 2] Scores saved to: {out_path}")
    print(f"  Processed {len(all_scores)} structures")


if __name__ == "__main__":
    main()
