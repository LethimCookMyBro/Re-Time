"""Reanalyze Grotti et al.'s public, already-corrected PTB daily ratios."""

import csv
import hashlib
import io
import math
import sys
import zipfile
from pathlib import Path


SHA256 = "c8c0a5baac3dbe04755b320a84efe4de040ba036a23256308e3daabf54c184cf"
C = 299_792_458
UNIT = 1e-17  # PTB CSV fractional-frequency unit, not a time offset.
SYSTEMATICS = ("u_Sr2_noL", "u_Sr1_noL", "u_Sr2_L", "u_Sr1_L", "u_grav")


def read_daily(data):
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("PTB source ZIP SHA-256 mismatch")
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        lines = archive.read("ratio_data.csv").decode("utf-8-sig").splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith("Date;Campaign;"))
    groups = {name: [] for name in ("Local 1", "Remote", "Local 2")}
    numeric = ("Sr2-Sr1", "u_tot", "u_stat", *SYSTEMATICS)
    for row in csv.DictReader(lines[header:], delimiter=";"):
        clean = {name: float(row[name]) for name in numeric}
        if not all(math.isfinite(value) for value in clean.values()) or clean["u_tot"] <= 0:
            raise ValueError("invalid daily clock ratio or uncertainty")
        groups[row["Campaign"]].append(clean | {"Campaign": row["Campaign"]})
    if any(len(group) != 5 for group in groups.values()):
        raise ValueError("expected five daily observations per campaign")
    return groups


def weights(rows, birge=1.0):
    raw = [1 / (row["u_tot"] * (birge if row["Campaign"] == "Local 1" else 1)) ** 2
           for row in rows]
    return [weight / math.fsum(raw) for weight in raw]


def weighted_mean(rows, linear_weights):
    return math.fsum(row["Sr2-Sr1"] * w for row, w in zip(rows, linear_weights))


def correlated_uncertainty(rows, linear_weights, birge):
    # Model the reported Local 1 excess scatter as extra independent variance.
    variance = math.fsum(w * w * (row["u_stat"] ** 2 + (
        row["u_tot"] ** 2 * (birge ** 2 - 1) if row["Campaign"] == "Local 1" else 0))
        for row, w in zip(rows, linear_weights))
    for systematic in SYSTEMATICS:
        contributions = {}
        for row, w in zip(rows, linear_weights):
            key = "all" if systematic.endswith("_noL") else row["Campaign"]
            contributions[key] = contributions.get(key, 0.0) + w * row[systematic]
        variance += math.fsum(total ** 2 for total in contributions.values())
    return math.sqrt(variance)


def main(path):
    groups = read_daily(path.read_bytes())
    first, remote, last = groups.values()
    local = first + last
    first_mean = weighted_mean(first, weights(first))
    birge = math.sqrt(math.fsum(((row["Sr2-Sr1"] - first_mean) / row["u_tot"]) ** 2
                                for row in first) / (len(first) - 1))
    local_weights, remote_weights = weights(local, birge), weights(remote)
    local_mean = weighted_mean(local, local_weights)
    remote_mean = weighted_mean(remote, remote_weights)
    unit_to_potential = UNIT * C ** 2
    net = remote_mean - local_mean
    potential = net * unit_to_potential
    signed_weights = remote_weights + [-w for w in local_weights]
    potential_u = correlated_uncertainty(remote + local, signed_weights, 1) * unit_to_potential
    inflated_u = correlated_uncertainty(remote + local, signed_weights, birge) * unit_to_potential
    controls = [first_mean, weighted_mean(last, weights(last))]
    leave_one_out = []
    for i in range(len(remote)):
        kept = remote[:i] + remote[i+1:]
        leave_one_out.append((weighted_mean(kept, weights(kept)) - local_mean) * unit_to_potential)
    print(f"Verified source ZIP SHA-256: {SHA256}")
    print("Input: PTB ratio_data.csv; 5 local-before + 5 remote + 5 local-after days")
    print(f"Local-before Birge ratio: {birge:.4f}")
    print(f"Local-before / local-after: {controls[0]:.3f} / {controls[1]:.3f} x 1e-17")
    print(f"Pooled local offset: {local_mean:.4f} x 1e-17")
    print(f"Remote comparison: {remote_mean:.4f} x 1e-17")
    print(f"Remote minus pooled local: {net * UNIT:.8e} fractional frequency")
    print(f"Clock-inferred geopotential: {potential:.3f} +/- {potential_u:.3f} m^2/s^2 (standard uncertainty)")
    print(f"Sensitivity: adding Birge excess as independent variance gives u = {inflated_u:.3f} m^2/s^2")
    print("Published clock-inferred / independent GNSS+geoid: 3918.1 +/- 2.6 / 3915.88 +/- 0.30 m^2/s^2")
    print(f"Reanalysis minus independent GNSS+geoid: {potential - 3915.88:+.3f} m^2/s^2")
    print(f"Dropping one remote day at a time: {min(leave_one_out):.3f} to {max(leave_one_out):.3f} m^2/s^2")
    print(f"Equivalent constant-rate offset over 86400 s: {net * UNIT * 86400 * 1e9:.4f} ns (derived, not measured)")
    if not (abs(potential - 3918.1) < 0.15 and abs(potential_u - 2.6) < 0.1):
        raise AssertionError("archival reanalysis failed published central-value/uncertainty cross-check")
    print("Published-result sanity check: PASS")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("PTB-source.zip"))
