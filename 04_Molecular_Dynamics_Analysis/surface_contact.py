"""Time-dependent nucleobase and backbone contact numbers."""
from analysis_common import cli_main, contact_number, positive


def run(system):
    """Count contacts using an explicitly supplied MD cutoff and counting definition."""
    settings = system.conf["contact_distance"]
    cutoff = positive(settings.get("cutoff_A"), "contact_distance.cutoff_A")
    counting = settings.get("counting")
    if counting not in ("unique_dna_atoms", "atom_pairs"):
        raise ValueError("Specify counting as unique_dna_atoms or atom_pairs; do not infer it from docking")
    rows = []
    for time_ps, box in system.frames():
        surface = system.surface_atoms.positions
        for strand, parts in system.classes.items():
            base = contact_number(parts["nucleobase"].positions, surface, cutoff, counting, box)
            backbone = contact_number(parts["backbone"].positions, surface, cutoff, counting, box)
            rows.append({"time_ps": time_ps, "strand": strand, "nucleobase_contacts": base,
                         "backbone_contacts": backbone, "total_contacts": base+backbone})
    system.write("surface_contact.csv", rows)


if __name__ == "__main__":
    cli_main(run, contacts=True)
