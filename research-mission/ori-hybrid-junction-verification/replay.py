"""Replay the published handoff, pure-trace bound, and vacuum core oracle."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "chronos/chronos_next_drive"))
from ori_hybrid_gate import exit_U, outer_mass_floor, printed_handoff, pure_trace_bound, side_exit_peak


def main(output):
    handoff = printed_handoff()
    band = pure_trace_bound(20, 4, 18, 38.1)  # illustrative regular annulus, not the matched paper data
    core = side_exit_peak()
    deep_H = 2.2e-12
    mass_m = outer_mass_floor(deep_H)
    edge = exit_U(.01, 1.)
    assert handoff["final_inner_orbit_signed_radius_strict_ceiling"] < 0
    assert band["min_variable_compactness"] > 1
    assert abs(exit_U(core["epsilon_star"], core["longitudinal_distance_at_star"]) + 1) < 2e-14
    assert edge > -1
    print(f"literal seam: circumference {handoff['axial_circumference']:.9g} vs {handoff['ori_circumference_if_same_coefficient']:.12g} m; L0={handoff['physical_axial_radius']:.12g} m")
    print(f"Fig. 2/Ori join: s3>{handoff['Ldeform_end_minor_radius_strict_floor']:.9g} m; L0-s3<{handoff['final_inner_orbit_signed_radius_strict_ceiling']:.12g} m")
    print(f"diagnostic band: 2M/R1 >= {band['min_variable_compactness']:.12g} (variable H) or {band['min_constant_compactness']:.12g} (constant H)")
    print(f"vacuum reference: epsilon_star={core['epsilon_star']:.12g} m^2; ell_star={core['longitudinal_distance_at_star']:.12g}; U_edge(.01,1)={edge:.12g} m^2")
    rows = dict(literal_handoff=handoff, diagnostic_pure_trace_band=band,
                constant_H_example=dict(H_inverse_m=deep_H, ADM_mass_strict_floor_m=mass_m,
                                        ADM_mass_strict_floor_kg=mass_m*299792458**2/6.67430e-11),
                reference_umbilical_core=core, U_edge_epsilon_p01_ell_1=edge,
                deep_reference_umbilical_core=side_exit_peak(1/(4*deep_H**2)),
                past_signal_with_physical_source=False)
    output.write_bytes((json.dumps(rows, indent=2, sort_keys=True, allow_nan=False) + "\n").encode())
    print("ORI_HYBRID_REPLAY_PASS")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    main(parser.parse_args().output)
