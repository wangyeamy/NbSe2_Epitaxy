"""Check V3 signed displacements against the bundled, converged QE XML records."""
import csv
from decimal import Decimal
from pathlib import Path, PurePosixPath
import xml.etree.ElementTree as ET
import zipfile


ROOT = Path(__file__).resolve().parent
CASES = {
    "-0.10": "m10", "-0.05": "m05", "-0.02": "minus", "-0.01": "mid",
    "0.00": "0", "0.01": "p01", "0.02": "p02", "0.05": "p05", "0.10": "p10",
}


def converged_energies():
    energies = {}
    with zipfile.ZipFile(ROOT / "records" / "revision_qe_records.zip") as archive:
        for name in archive.namelist():
            path = PurePosixPath(name)
            if path.suffix != ".xml" or "raw" not in path.parts:
                continue
            i = path.parts.index("raw")
            group, case = path.parts[i - 1], path.parts[i + 1]
            array_job = group.rsplit("_", 1)[-1]
            with archive.open(name) as stream:
                output = ET.parse(stream).getroot().find("output")
            if output.findtext("convergence_info/scf_conv/convergence_achieved", "").strip() == "true":
                key = (array_job, case)
                if key in energies:
                    raise ValueError(f"More than one converged XML for {key}")
                energies[key] = 2 * Decimal(output.findtext("total_energy/etot"))
    return energies


def main():
    energies = converged_energies()
    with (ROOT / "Source_data_signed_displacement.csv").open(newline="", encoding="utf-8-sig") as src:
        rows = list(csv.DictReader(src))
    if sorted(row["q_A"] for row in rows) != sorted(CASES.keys() - {"0.10"}):
        raise ValueError("The eight displacements with paired original energies must each appear once.")
    verified = 0
    for row in rows:
        q = row["q_A"]
        for state, prefix in (("encapsulated", "C"), ("unencapsulated", "U")):
            job = row[f"{state}_Slurm_job"].split("_")[0]
            reported = row[f"{state}_QE_total_energy_Ry"]
            raw = energies[(job, prefix + CASES[q])]
            if abs(raw - Decimal(reported)) > Decimal("2e-11"):
                raise ValueError(f"Energy mismatch at {state} q={q}: XML {raw} Ry, table {reported} Ry.")
            verified += 1
    with (ROOT / "figures/fig4_s7/Figure_S7_source_data.csv").open(newline="", encoding="utf-8-sig") as src:
        figure_rows = list(csv.DictReader(src))
    if sorted(Decimal(row["q_A"]) for row in figure_rows) != sorted(map(Decimal, CASES)):
        raise ValueError("The nine figure displacements must each appear once.")
    paired = {Decimal(row["q_A"]): row for row in rows}
    energy_columns = ("encapsulated_deformation_meV_per_supercell", "unencapsulated_deformation_meV_per_supercell",
                      "interaction_change_meV_per_supercell")
    for row in figure_rows:
        q = Decimal(row["q_A"])
        enc, unenc, change = (Decimal(row[col]) for col in energy_columns)
        if abs(enc - unenc - change) > Decimal("0.00011"):
            raise ValueError(f"Inconsistent Fig. S7 energy difference at q={q}.")
        if q in paired and any(Decimal(paired[q][col]) != Decimal(row[col]) for col in energy_columns):
            raise ValueError(f"Displacement and figure tables differ at q={q}.")
    print(f"Verified {verified} total energies against QE XML and {len(figure_rows)} paired deformation differences.")


if __name__ == "__main__":
    main()
