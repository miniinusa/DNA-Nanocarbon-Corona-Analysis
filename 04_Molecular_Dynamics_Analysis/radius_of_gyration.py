"""Mass-weighted Rg in nm from saved Cartesian coordinates (no PBC correction)."""
from analysis_common import cli_main, rg_mass_weighted


def run(system):
    """Calculate group-specific Rg and compare the specified production endpoints."""
    groups = {"DNA_all": system.dna, "Nanocarbon_all": system.surface,
              "Complex_all": system.complex}
    groups.update({f"DNA_{name}": ag for name, ag in system.strands.items()})
    rows = []
    for time_ps, _ in system.frames():
        for name, atoms in groups.items():
            rows.append({"time_ps": time_ps, "group": name,
                         "Rg_nm": rg_mass_weighted(atoms.positions, atoms.masses)/10.0})
    summary = []
    for name in groups:
        data = [r for r in rows if r["group"] == name]
        initial, final = data[0], system.summary_frame(data)
        r0, r1 = initial["Rg_nm"], final["Rg_nm"]
        summary.append({"group": name, "initial_ps": initial["time_ps"],
                        "final_ps": final["time_ps"], "Rg_initial_nm": r0,
                        "Rg_final_nm": r1, "delta_nm": r1-r0,
                        "delta_percent": (r1-r0)/r0*100 if r0 > 0 else None})
    system.write("radius_of_gyration.csv", rows)
    system.write("radius_of_gyration_summary.csv", summary)


if __name__ == "__main__":
    cli_main(run)
