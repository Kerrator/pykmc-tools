#!/usr/bin/env python3
"""
build_gb_inputs.py
==================
Generate a complete, self-consistent set of LAMMPS input files for
grain-boundary creation, alloy assignment, minimisation, and energy
calculation — all driven by config.py.

Usage
-----
    python -m pykmc_tools.periodic_system_generator grain-boundary

Output (written to config.GB_PARAMS["outdir"])
------
    in.find_minimum.lmp     Find a0 and ecoh for the potential.
    gb_potential.lmp         Pair-style definition.
    gb_orientations.lmp      Crystal orientations for both grains.
    gb_params.lmp            Minimisation tolerances and counters.
    gb_params_material.lmp   Derived box sizes, translation grid, overlap sweep.
    gb_minimize.lmp          Centro-symmetry, two-stage CG, GB-energy calc.
    in.gb_create.lmp         Master driver (loop over translations + overlaps).
    run_gb.sh                Convenience launcher.

Design notes
------------
- Atom types are purely chemical (1 = element 1, 2 = element 2, ...).
  Grain identity is tracked via LAMMPS groups, not extra types.
  This replaces the original 8-type scheme.
- Alloy fractions are applied identically to both grains via
  `set group <grain> type/fraction`.
- The translation / overlap-distance grid follows Tschopp's algorithm
  (Computational Materials Science 44, 2008).
"""

from __future__ import annotations

import math
import textwrap
from pathlib import Path

from . import config as cfg


def _orient_str(vec: list[int]) -> str:
    """Format [h, k, l] as a space-separated string."""
    return " ".join(str(v) for v in vec)


def _vec_mag(vec: list[int]) -> float:
    return math.sqrt(sum(v * v for v in vec))


# =====================================================================
# Template writers
# =====================================================================

def write_potential(outdir: Path) -> None:
    """Write gb_potential.lmp."""
    elems = cfg.ELEMENTS
    n = len(elems)
    pot = cfg.POTENTIAL
    type_string = " ".join(elems)
    coeff_line = pot["pair_coeff"].format(
        potential_file=pot["file"], type_string=type_string
    )

    lines = [
        "# --- Interatomic potential (auto-generated) ---",
        f"pair_style {pot['style']}",
        f"pair_coeff {coeff_line}",
        f"neighbor 2.0 bin",
        f"neigh_modify delay 10 check yes",
    ]
    for cmd in pot.get("extra_commands", []):
        lines.append(cmd)

    (outdir / "gb_potential.lmp").write_text("\n".join(lines) + "\n")


def write_find_minimum(outdir: Path) -> None:
    """
    Write in.find_minimum.lmp — determines a0, ecoh, and lattice type
    by building a small unit cell, minimising, and storing results.
    """
    elems = cfg.ELEMENTS
    lat = cfg.LATTICE["type"].lower()
    a_guess = cfg.LATTICE["a"]

    # If cohesive energy is provided, skip the search
    if cfg.COHESIVE_ENERGY is not None:
        text = textwrap.dedent(f"""\
            # --- Cohesive energy provided in config (skip search) ---
            variable a0   equal {a_guess}
            variable ecoh equal {cfg.COHESIVE_ENERGY}
            variable lat  string {lat}
            variable latnum equal {"1" if lat == "fcc" else "2"}
        """)
        (outdir / "in.find_minimum.lmp").write_text(text)
        return

    # Full search routine
    lines = [
        f"# ============================================================",
        f"# in.find_minimum.lmp",
        f"# Find equilibrium lattice constant and cohesive energy",
        f"# for {lat.upper()} {elems[0]} (primary element).",
        f"# ============================================================",
        f"clear",
        f"units metal",
        f"dimension 3",
        f"boundary p p p",
        f"atom_style atomic",
        f"atom_modify map array",
        f"",
        f"variable lat string {lat}",
        f'variable latnum equal {"1" if lat == "fcc" else "2"}',
        f"variable a_guess equal {a_guess}",
        f"",
        f"lattice ${{lat}} ${{a_guess}}",
        f"region box_fm block 0 1 0 1 0 1 units lattice",
        f"create_box {len(elems)} box_fm",
        f"create_atoms 1 box_fm",
        f"",
        f"# Masses",
    ]
    for i, e in enumerate(elems, 1):
        lines.append(f"mass {i} {cfg.MASSES[e]:.6f}  # {e}")
    lines += [
        f"",
        f"include gb_potential.lmp",
        f"",
        f"# Relax box to find equilibrium",
        f"fix fm_relax all box/relax iso 0.0 vmax 0.001",
        f"thermo 10",
        f"thermo_style custom step pe lx ly lz press",
        f"min_style cg",
        f"minimize 1e-25 1e-25 5000 10000",
        f"unfix fm_relax",
        f"",
        f"# Extract results",
        f"variable a0   equal (lx)",
        f"variable ecoh equal (pe/count(all))",
        f"",
        f'print "Equilibrium lattice constant: ${{a0}} A"',
        f'print "Cohesive energy:              ${{ecoh}} eV/atom"',
    ]
    text = "\n".join(lines) + "\n"
    (outdir / "in.find_minimum.lmp").write_text(text)


def write_orientations(outdir: Path) -> None:
    """Write gb_orientations.lmp from config.GB_ORIENTATION."""
    ori = cfg.GB_ORIENTATION
    c1 = ori["crystal_1"]
    c2 = ori["crystal_2"]

    lines = [
        f"# Grain-boundary orientation: {ori['label']}",
        f"# Z is perpendicular to the GB plane.",
        "",
        "# --- Crystal 1 (upper grain) ---",
    ]
    for axis in ("x", "y", "z"):
        for i, v in enumerate(c1[axis]):
            lines.append(f"variable {axis}1{i+1} equal {v}")
    lines += [
        "",
        "# --- Crystal 2 (lower grain) ---",
    ]
    for axis in ("x", "y", "z"):
        for i, v in enumerate(c2[axis]):
            lines.append(f"variable {axis}2{i+1} equal {v}")

    (outdir / "gb_orientations.lmp").write_text("\n".join(lines) + "\n")


def write_params(outdir: Path) -> None:
    """Write gb_params.lmp — minimisation tolerances and counter."""
    p = cfg.GB_PARAMS
    text = textwrap.dedent(f"""\
        # --- Minimisation parameters (auto-generated) ---
        variable etol    equal {p['etol']}
        variable ftol    equal {p['ftol']}
        variable maxiter equal {p['maxiter']}
        variable maxeval equal {p['maxeval']}
        variable counter equal 0
    """)
    (outdir / "gb_params.lmp").write_text(text)


def write_params_material(outdir: Path) -> None:
    """
    Write gb_params_material.lmp — box dimensions, translation grid, and
    overlap-distance sweep derived from lattice + orientation.
    """
    p = cfg.GB_PARAMS
    lat = cfg.LATTICE["type"].lower()

    text = textwrap.dedent(f"""\
        # --- Material parameters (auto-generated) ---
        variable latparam      equal ${{a0}}
        variable minimumenergy equal ${{ecoh}}
        variable lattype       string ${{lat}}
        variable inc           equal "v_latparam / 6"

        # Delete temporary variables from find_minimum
        variable a0   delete
        variable ecoh delete
        variable lat  delete

        # Periodic repeat lengths along each orient direction
        variable xsize1 equal "sqrt(v_x11^2 + v_x12^2 + v_x13^2)"
        variable ysize1 equal "sqrt(v_y11^2 + v_y12^2 + v_y13^2)"
        variable zsize1 equal "sqrt(v_z11^2 + v_z12^2 + v_z13^2)"
        variable xsize2 equal "sqrt(v_x21^2 + v_x22^2 + v_x23^2)"
        variable ysize2 equal "sqrt(v_y21^2 + v_y22^2 + v_y23^2)"
        variable zsize2 equal "sqrt(v_z21^2 + v_z22^2 + v_z23^2)"

        # Use the SMALLER periodic length to guarantee commensurability
        if "${{xsize1}} <= ${{xsize2}}" then &
            "variable xsize equal ${{xsize1}}" else &
            "variable xsize equal ${{xsize2}}"
        if "${{ysize1}} <= ${{ysize2}}" then &
            "variable ysize equal ${{ysize1}}" else &
            "variable ysize equal ${{ysize2}}"
        if "${{zsize1}} <= ${{zsize2}}" then &
            "variable zsize equal ${{zsize1}}" else &
            "variable zsize equal ${{zsize2}}"

        # Box dimensions (Angstrom)
        variable xlen  equal "(v_xsize * v_latparam * {p['xy_mult']})"
        variable ylen  equal "(v_ysize * v_latparam * {p['xy_mult']})"
        variable zlen1 equal "(v_zsize * v_latparam * {p['z_mult']})"
        variable zlen2 equal "-(v_zsize * v_latparam * {p['z_mult']})"

        # Translation grid (number of increments along x, y)
        variable xinc equal "floor(v_xlen / v_inc)"
        variable yinc equal "floor(v_ylen / v_inc)"

        # Overlap-deletion sweep
        variable tmp_nn_fcc equal "sqrt(2)/2 * v_latparam"
        variable tmp_nn_bcc equal "sqrt(3)/2 * v_latparam"
        if "${{latnum}} == 1" then &
            "variable neighdist equal ${{tmp_nn_fcc}}" else &
            "variable neighdist equal ${{tmp_nn_bcc}}"
        variable overlapstart equal "v_neighdist * {p['overlap_frac_start']:.6f}"
        variable overlapend   equal "v_neighdist * {p['overlap_frac_end']:.6f}"
        variable overlapinc   equal "ceil((v_overlapend - v_overlapstart) / {p['overlap_step']})"
        variable overlapmove  equal "(v_overlapend - v_overlapstart) / v_overlapinc"
        variable overlapboth  equal {"2" if p['overlap_both'] else "1"}
    """)
    (outdir / "gb_params_material.lmp").write_text(text)


def write_minimize(outdir: Path) -> None:
    """Write gb_minimize.lmp — two-stage CG relaxation + GB energy."""
    text = textwrap.dedent("""\
        # --- Compute settings ---
        compute csym all centro/atom ${lattype}
        compute eng  all pe/atom
        compute eatoms all reduce sum c_eng

        # --- Stage 1: fixed-box CG ---
        reset_timestep 0
        thermo 10
        thermo_style custom step pe lx ly lz press pxx pyy pzz c_eatoms
        min_style cg
        minimize ${etol} ${ftol} ${maxiter} ${maxeval}

        # --- Stage 2: relax box in z (perpendicular to GB) ---
        reset_timestep 0
        thermo 10
        thermo_style custom step pe lx ly lz press pxx pyy pzz c_eatoms
        fix box_relax all box/relax z 0.0 vmax 0.01
        min_style cg
        minimize ${etol} ${ftol} ${maxiter} ${maxeval}
        unfix box_relax

        # --- GB energy ---
        variable esum     equal "v_minimumenergy * count(all)"
        variable xseng    equal "c_eatoms - (v_minimumenergy * count(all))"
        variable gbarea   equal "lx * ly * 2"
        variable gbe      equal "(c_eatoms - (v_minimumenergy * count(all))) / v_gbarea"
        variable gbemJm2  equal ${gbe}*16021.7733
        variable gbernd   equal round(${gbemJm2})
        print "GB energy: ${gbemJm2} mJ/m^2"

        # Store atom count for duplicate-configuration check
        variable atomprev equal ${natoms}
    """)
    (outdir / "gb_minimize.lmp").write_text(text)


def write_master(outdir: Path) -> None:
    """
    Write in.gb_create.lmp — master driver.

    Key improvement over the original: atom types are purely chemical
    (1 = element_1, 2 = element_2, ...).  Grain membership is tracked
    via LAMMPS groups "upper" and "lower", not via extra type IDs.
    Alloy fractions are applied uniformly to both grains.
    """
    elems = cfg.ELEMENTS
    n_types = len(elems)
    label = cfg.GB_ORIENTATION["label"]

    # Get default composition from config
    from .generate_single_crystal import compositions_from_config
    comps = compositions_from_config()
    default_comp = comps[0] if comps else {e: (1.0 / n_types) for e in elems}

    type_desc = "  ".join(f"type {i} = {e}" for i, e in enumerate(elems, 1))

    lines = [
        "#################################################################",
        "# in.gb_create.lmp",
        "# Grain-boundary creation with alloy assignment",
        "#",
        "# Auto-generated by build_gb_inputs.py from config.py.",
        "# Based on the Tschopp algorithm (Comp. Mater. Sci. 44, 2008).",
        "#",
        f"# Atom types are CHEMICAL SPECIES ONLY:",
        f"#   {type_desc}",
        "# Grain identity is tracked via groups \"upper\" / \"lower\".",
        "#",
        "# Override alloy fractions at runtime:",
        "#   lmp -var frac_Fe 0.10 < in.gb_create.lmp",
        "#################################################################",
        "",
        f"variable gbname  index {label}",
        "variable oriname index gb_orientations.lmp",
        "variable potname index gb_potential.lmp",
        "",
        "# === Alloy fractions (editable or pass via -var) ===",
    ]

    # Solute fraction variables and set commands
    alloy_upper_lines = []
    alloy_lower_lines = []
    seed_counter = 1001
    for i, e in enumerate(elems[1:], start=2):
        frac = default_comp.get(e, 0.0)
        lines.append(f"# Solute fraction for {e} (override: lmp -var frac_{e} <value>)")
        lines.append(f"variable frac_{e} equal {frac:.4f}")
        alloy_upper_lines.append(
            f"set group upper type/fraction {i} ${{frac_{e}}} {seed_counter}"
        )
        seed_counter += 2
        alloy_lower_lines.append(
            f"set group lower type/fraction {i} ${{frac_{e}}} {seed_counter}"
        )
        seed_counter += 2
    lines.append("")

    lines += [
        "# === Find equilibrium lattice constant and cohesive energy ===",
        "include in.find_minimum.lmp",
        "include ${oriname}",
        "include gb_params.lmp",
        "include gb_params_material.lmp",
        "",
        "# === Loop over translation grid x overlap distances ===",
        "label loopa",
        "variable a loop ${xinc}",
        'variable tx equal "(v_a - 1) / v_xinc * v_xsize"',
        "label loopb",
        "variable b loop ${yinc}",
        'variable ty equal "(v_b - 1) / v_yinc * v_ysize"',
        "label loopd",
        "variable d loop ${overlapboth}",
        "label loopc",
        "variable c loop ${overlapinc}",
        'variable overlapdist equal "v_overlapstart + v_overlapmove * (v_c - 1)"',
        'print "Overlap distance: ${overlapdist}"',
        "",
        "# --- Counter and output directory ---",
        "variable ctemp equal ${counter} + 1",
        "variable counter equal ${ctemp}",
        "variable ctemp delete",
        'print "Counter: ${counter}"',
        "shell mkdir -p ${gbname}",
        "",
        "# === Initialise simulation ===",
        "clear",
        "units metal",
        "dimension 3",
        "boundary p p p",
        "atom_style atomic",
        "atom_modify map array",
        "",
        "# === Create bicrystal ===",
        "lattice ${lattype} ${latparam}",
        "region whole block 0.0 ${xlen} 0.0 ${ylen} ${zlen2} ${zlen1} units box",
        f"create_box {n_types} whole",
        "",
        "# Upper grain (z > 0)",
        "region rgn_upper block INF INF INF INF -0.01 ${zlen1} units box",
        "lattice ${lattype} ${latparam} &",
        "    orient x ${x11} ${x12} ${x13} &",
        "    orient y ${y11} ${y12} ${y13} &",
        "    orient z ${z11} ${z12} ${z13}",
        "create_atoms 1 region rgn_upper",
        "group upper region rgn_upper",
        "",
        "# Lower grain (z < 0)",
        "region rgn_lower block INF INF INF INF ${zlen2} 0.01 units box",
        "lattice ${lattype} ${latparam} &",
        "    orient x ${x21} ${x22} ${x23} &",
        "    orient y ${y21} ${y22} ${y23} &",
        "    orient z ${z21} ${z22} ${z23}",
        "create_atoms 1 region rgn_lower",
        "group lower region rgn_lower",
        "",
        "# === Assign alloy composition (both grains independently) ===",
    ]
    lines += alloy_upper_lines
    lines += alloy_lower_lines
    lines.append("")

    lines.append("# === Masses ===")
    for i, e in enumerate(elems, 1):
        lines.append(f"mass {i} {cfg.MASSES[e]:.6f}  # {e}")
    lines.append("")

    lines += [
        "# === Potential ===",
        "include ${potname}",
        "",
        "# === Displace upper grain and delete overlapping atoms ===",
        "displace_atoms upper move ${tx} ${ty} 0 units lattice",
        'if "$d == 1" then "delete_atoms overlap ${overlapdist} lower upper"',
        'if "$d == 2" then "delete_atoms overlap ${overlapdist} upper lower"',
        "",
        "# Skip if this configuration is identical to a previous one",
        'if "$c == 1" then "variable atomprev equal 1"',
        'variable natoms equal "count(all)"',
        'print "Previous: ${atomprev}, Present: ${natoms}"',
        'if "${atomprev} == ${natoms}" then "jump in.gb_create.lmp loopend"',
        "",
        "# === Minimise and compute GB energy ===",
        "include gb_minimize.lmp",
        "",
        "# === Write output ===",
        "shell cd ${gbname}",
        f'write_data ${{gbname}}_{"_".join(elems)}_GBE_${{gbernd}}_${{natoms}}_${{counter}}.dat',
        "shell cd ..",
        "",
        "# === End loop structure ===",
        "label loopend",
        "next c",
        "jump in.gb_create.lmp loopc",
        "variable c delete",
        "next d",
        "jump in.gb_create.lmp loopd",
        "variable d delete",
        "next b",
        "jump in.gb_create.lmp loopb",
        "variable b delete",
        "next a",
        "jump in.gb_create.lmp loopa",
        'print "All done"',
    ]

    (outdir / "in.gb_create.lmp").write_text("\n".join(lines) + "\n")


def write_run_script(outdir: Path) -> None:
    """Write a convenience bash launcher."""
    elems = cfg.ELEMENTS
    frac_args = " ".join(f"-var frac_{e} 0.05" for e in elems[1:])
    text = textwrap.dedent(f"""\
        #!/usr/bin/env bash
        # Run the GB creation workflow.
        # Adjust the LAMMPS executable path and alloy fractions as needed.

        LAMMPS_EXE="${{LAMMPS_EXE:-lmp}}"

        # Override alloy fractions here (or pass as environment variables):
        $LAMMPS_EXE {frac_args} < in.gb_create.lmp
    """)
    script = outdir / "run_gb.sh"
    script.write_text(text)
    script.chmod(0o755)


# =====================================================================
# Main
# =====================================================================
def main() -> None:
    outdir = Path(cfg.GB_PARAMS["outdir"])
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"Building GB LAMMPS inputs in: {outdir.resolve()}")
    print(f"  Elements:    {cfg.ELEMENTS}")
    print(f"  Lattice:     {cfg.LATTICE['type'].upper()}, a = {cfg.LATTICE['a']} A")
    print(f"  Orientation: {cfg.GB_ORIENTATION['label']}")

    write_potential(outdir)
    write_find_minimum(outdir)
    write_orientations(outdir)
    write_params(outdir)
    write_params_material(outdir)
    write_minimize(outdir)
    write_master(outdir)
    write_run_script(outdir)

    print("\nGenerated files:")
    for f in sorted(outdir.iterdir()):
        print(f"  {f.name}")
    print("\nTo run:")
    print(f"  cd {outdir}")
    print(f"  # Copy your potential file ({cfg.POTENTIAL['file']}) into this directory")
    print(f"  bash run_gb.sh")


if __name__ == "__main__":
    main()
