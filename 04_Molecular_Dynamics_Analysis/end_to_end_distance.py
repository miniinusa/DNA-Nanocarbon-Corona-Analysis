"""DNA 5'-3' end-to-end distance in nm from saved Cartesian coordinates."""
from analysis_common import cli_main, e2e_distance


def select_terminal(strand, name, first):
    residues = strand.residues
    if len(residues) < 2:
        raise ValueError("Each strand must contain at least two complete residues")
    # Residues must be ordered 5' to 3' in the topology.
    residue = residues[0] if first else residues[-1]
    selected = set(strand.indices)
    matches = [atom for atom in residue.atoms if atom.index in selected and atom.name == name]
    if len(matches) != 1:
        raise ValueError(f"Expected one {name} atom in terminal residue {residue.resid}; found {len(matches)}")
    return matches[0]


def run(system):
    """Calculate O5T to O3' Euclidean distances separately for each DNA strand."""
    pairs = {name: (select_terminal(ag, "O5T", True), select_terminal(ag, "O3'", False))
             for name, ag in system.strands.items()}
    rows = []
    for time_ps, _ in system.frames():
        for name, (first, last) in pairs.items():
            rows.append({"time_ps": time_ps, "strand": name,
                         "end_to_end_nm": e2e_distance(first.position, last.position)/10.0})
    summary = []
    for name in pairs:
        data = [r for r in rows if r["strand"] == name]
        initial, final = data[0], system.summary_frame(data)
        d0, d1 = initial["end_to_end_nm"], final["end_to_end_nm"]
        summary.append({"strand": name, "initial_ps": initial["time_ps"],
                        "final_ps": final["time_ps"], "initial_nm": d0, "final_nm": d1,
                        "delta_nm": d1-d0})
    system.write("end_to_end_distance.csv", rows)
    system.write("end_to_end_distance_summary.csv", summary)


if __name__ == "__main__":
    cli_main(run)
