#!/usr/bin/env python3
"""Build a scoring-failure-only big-box mis-docking gallery, stratified by size.

Candidates are scoring failures from the experimental-pose minimization.  Each
is re-docked with a large box; cases whose big-box pose is <2 A are dropped, so
the gallery never shows a correct big-box dock.
"""
from __future__ import annotations

import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_misdocking_gallery as gal  # noqa: E402
import build_misdocking_gallery_full as full  # noqa: E402

OUT = ROOT / "analysis/redock_full/misdocking_gallery_scoring"
CHIMERAX = Path.home() / ".local/bin/chimerax"

CANDIDATES = {
    # all seven scoring failures at exactly 12 heavy atoms
    "12": ["lig_109", "lig_062", "lig_091", "lig_005", "lig_051", "lig_053",
           "lig_024"],
    "13-18": ["lig_061", "lig_058", "lig_102", "lig_115", "lig_106", "lig_230",
              "lig_207", "lig_108", "lig_079", "lig_092", "lig_104", "lig_105",
              "lig_019", "lig_011"],
    "19-25": ["lig_242", "lig_029", "lig_126", "lig_139", "lig_172", "lig_147",
              "lig_154", "lig_184", "lig_117", "lig_037", "lig_133", "lig_030",
              "lig_129"],
    ">=25": ["lig_227", "lig_211", "lig_123", "lig_152", "lig_127", "lig_163",
             "lig_228", "lig_235", "lig_146", "lig_027", "lig_028", "lig_186",
             "lig_122", "lig_149", "lig_125", "lig_118"],
}


def chimerax_script(case, pdb, resname, heavy, tight, big, big_aligned, gap,
                    session_dir):
    complex_pdb = OUT / "pdbs" / f"{case}_complex.pdb"
    lines = [
        f"open {complex_pdb}",
        "set bgColor white",
        "lighting full",
        "color #1/A,B gray",
        "color #1/C green",
        "color #1/D magenta",
        "style #1/A,B stick",
        "style #1/C,D stick",
        "size #1/C,D stickRadius 0.32",
        "select zone #1/C 5",
        "show sel & sidechain",
        "style sel & sidechain stick",
        "color sel & sidechain tan",
        f'2dlabels create rmsd text "scoring failure | big box obrms {big:.2f} A | obrms -m {big_aligned:.2f} A | tight box {tight:.2f} A" color black xpos 0.02 ypos 0.94',
        f'2dlabels create case text "{case} / {pdb} / {resname} / {heavy} heavy atoms" color black xpos 0.02 ypos 0.90',
        f'2dlabels create diag text "minimized crystal pose is {gap:+.2f} kcal/mol above the docked pose" color black xpos 0.02 ypos 0.86',
        '2dlabels create legend text "green = crystal ligand | magenta = big-box vinardock pose | tan = pocket side chains" color black xpos 0.02 ypos 0.82',
        "view #1/C",
        "zoom 1.5",
        f"save {session_dir / (case + '.cxs')}",
        "quit",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    metrics = pd.read_csv(ROOT / "analysis/redock_full/redock_full_metrics.csv")
    metrics = metrics.set_index("pub")
    diag = pd.read_csv(ROOT / "analysis/minimize_full/minimized_poses.csv")
    diag = diag.set_index("pub")

    tasks = []
    for bin_name, cases in CANDIDATES.items():
        for case in cases:
            if case in metrics.index and case in diag.index:
                tasks.append((bin_name, case, metrics.loc[case].pdb))
    print(f"screening {len(tasks)} scoring-failure candidates with the big box")

    def screen(task):
        bin_name, case, pdb = task
        result, error = full.run_bigbox(case, pdb)
        return bin_name, case, pdb, result, error

    screened = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        for bin_name, case, pdb, result, error in pool.map(screen, tasks):
            if result is None:
                print(f"  {case}: {error}")
                continue
            big = result["obrms"]
            aligned = result["aligned"]
            diagnosis = str(diag.loc[case].diagnosis)
            gap = float(diag.loc[case].energy_gap_min_minus_docked)
            keep = (big is not None and big > 2
                    and "scoring failure" in diagnosis)
            print(f"  {case} [{bin_name}] tight {metrics.loc[case].obrms_inframe:.2f} "
                  f"big {big if big is not None else float('nan'):.2f} "
                  f"{'KEEP' if keep else 'drop'}")
            if keep:
                screened.append({
                    "bin": bin_name, "pub": case, "pdb": pdb,
                    "resname": metrics.loc[case].resname,
                    "heavy_atoms": int(metrics.loc[case].heavy_atoms),
                    "tight_box_obrms": round(float(metrics.loc[case].obrms_inframe), 2),
                    "tight_box_aligned": round(float(metrics.loc[case].obrms_aligned), 2)
                    if pd.notna(metrics.loc[case].obrms_aligned) else "",
                    "big_box_obrms": round(float(big), 2),
                    "big_box_aligned": round(float(aligned), 2)
                    if aligned is not None else "",
                    "big_box_score": result["score"],
                    "energy_gap_min_minus_docked": round(gap, 2),
                    "pose": str(result["pose"]),
                    "crystal": str(result["crystal"]),
                })

    # up to four per bin, ordered by the biggest in-frame miss
    selected = []
    for bin_name in CANDIDATES:
        subset = sorted([r for r in screened if r["bin"] == bin_name],
                        key=lambda r: -r["big_box_obrms"])[:10]
        selected.extend(subset)
        print(f"{bin_name}: selected {len(subset)}")

    for path in (OUT / "pdbs", OUT / "chimerax", OUT / "sessions"):
        path.mkdir(parents=True, exist_ok=True)
    rows = []
    for item in selected:
        case = item["pub"]
        receptor_path = ROOT / f"analysis/redock_native/receptors/{item['pdb']}_A.pdb"
        receptor = gal.heavy_atoms(receptor_path)
        crystal = gal.heavy_atoms(Path(item["crystal"]))
        docked = gal.heavy_atoms(Path(item["pose"]))
        gal.write_complex(receptor, crystal, docked, OUT / "pdbs" / f"{case}_complex.pdb",
                          {"resname": "CRY", "chain": "C"},
                          {"resname": "DCK", "chain": "D"})
        big_aligned = item["big_box_aligned"]
        if not isinstance(big_aligned, (int, float)):
            big_aligned = float("nan")
        (OUT / "chimerax" / f"{case}.cxc").write_text(
            chimerax_script(case, item["pdb"], item["resname"], item["heavy_atoms"],
                            item["tight_box_obrms"], item["big_box_obrms"],
                            big_aligned,
                            item["energy_gap_min_minus_docked"], OUT / "sessions"))
        if CHIMERAX.is_file():
            try:
                subprocess.run([str(CHIMERAX), "--nogui", "--exit", "--script",
                                str(OUT / "chimerax" / f"{case}.cxc")],
                               capture_output=True, text=True, timeout=180)
            except subprocess.TimeoutExpired:
                print(f"  chimerax timeout for {case}")
        rows.append({key: item[key] for key in (
            "bin", "pub", "pdb", "resname", "heavy_atoms",
            "tight_box_obrms", "tight_box_aligned", "big_box_obrms",
            "big_box_aligned", "big_box_score", "energy_gap_min_minus_docked")})

    with (OUT / "cases.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    lines = [
        "# Scoring-failure mis-docking gallery",
        "",
        "Every case is a **scoring failure**: BFGS minimization starting from the",
        "crystal pose ends above the docked pose, and the large-box pose is still",
        ">2 A from the crystal (`obrms` default, no alignment). Correct big-box",
        "docks are excluded.",
        "",
        "Up to ten examples are shown per heavy-atom bin. The 12-heavy bin",
        "contains all seven scoring failures at that exact size.",
        "",
        "Open with `chimerax sessions/<case>.cxs` or `chimerax chimerax/<case>.cxc`.",
        "Green = crystal ligand, magenta = big-box vinardock pose, tan = pocket",
        "side chains.",
        "",
        "| Bin (heavy atoms) | Case | PDB | Residue | Heavy | Tight box | Big box | Big box `-m` | Gap (kcal/mol) |",
        "|---|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for item in rows:
        lines.append(
            f"| {item['bin']} | {item['pub']} | {item['pdb']} | {item['resname']} | "
            f"{item['heavy_atoms']} | {item['tight_box_obrms']:.2f} | "
            f"**{item['big_box_obrms']:.2f}** | {item['big_box_aligned']} | "
            f"{item['energy_gap_min_minus_docked']:+.2f} |")
    lines.extend([
        "",
        "`obrms` is the no-alignment pose metric; `obrms -m` is the aligned",
        "value. The gap is minimized-crystal minus docked energy: positive means",
        "the scoring function genuinely prefers the docked pose.",
        "",
        "## Files",
        "",
        "- `pdbs/<case>_complex.pdb` — receptor + crystal (chain C, `CRY`) + docked (chain D, `DCK`).",
        "- `chimerax/<case>.cxc` — reproducible ChimeraX commands.",
        "- `sessions/<case>.cxs` — saved ChimeraX sessions.",
        "- `cases.csv` — the table above.",
    ])
    (OUT / "README.md").write_text("\n".join(lines) + "\n")
    print(f"\nbuilt {len(rows)} cases in {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
