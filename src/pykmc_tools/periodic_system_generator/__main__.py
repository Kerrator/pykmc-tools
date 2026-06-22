"""
CLI entry point for the Periodic System Generator.

Usage:
    python -m pykmc_tools.periodic_system_generator single-crystal
    python -m pykmc_tools.periodic_system_generator grain-boundary
    python -m pykmc_tools.periodic_system_generator slab
    python -m pykmc_tools.periodic_system_generator minimize
    python -m pykmc_tools.periodic_system_generator vacancies
    python -m pykmc_tools.periodic_system_generator bulk-defects
"""

import sys


def main() -> None:
    """Dispatch to the appropriate generator based on the subcommand."""
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        print("Usage: python -m pykmc_tools.periodic_system_generator <command>")
        print()
        print("Commands:")
        print("  single-crystal   Generate random substitutional alloy .data files")
        print("  grain-boundary   Generate LAMMPS grain-boundary input files")
        print("  slab             Generate slab with step edge from single-crystal")
        print("  minimize         Run LAMMPS CG minimization on generated structures")
        print("  vacancies        Create surface vacancy variants from slab structures")
        print("  bulk-defects     Build a bulk FCC cube with vacancies + <100> SIA dumbbells")
        sys.exit(0)

    cmd = sys.argv[1].lower().replace("_", "-")

    if cmd == "single-crystal":
        from .generate_single_crystal import main as sc_main
        sc_main()
    elif cmd == "grain-boundary":
        from .build_gb_inputs import main as gb_main
        gb_main()
    elif cmd == "slab":
        from .generate_slab import main as slab_main
        slab_main()
    elif cmd == "minimize":
        from .minimize import main as min_main
        min_main()
    elif cmd == "vacancies":
        from .vacancies import main as vac_main
        vac_main()
    elif cmd == "bulk-defects":
        from .bulk_defects import main as bd_main
        bd_main()
    else:
        print(f"Unknown command: {sys.argv[1]}")
        print("Use 'single-crystal', 'grain-boundary', 'slab', 'minimize', "
              "'vacancies', or 'bulk-defects'")
        sys.exit(1)


if __name__ == "__main__":
    main()
