#!/usr/bin/env python3
"""
Standalone zero-dependency replay and paired sabotage harness for the strict-C99
interval certifier (`code/ah_cert.c`) of WP67 (Two-Vortex Planar Abelian-Higgs
Spectral Wall Threshold and Dipole Resonance, d in [4/5, 8/5]).

Zero bare `assert` statements (all checks raise RuntimeError / SystemExit).
"""
import argparse
import concurrent.futures
import os
import re
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "ah_cert.c")
CFLAGS = [
    "-std=c99",
    "-pedantic-errors",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-fno-fast-math",
    "-ffp-contract=off",
    "-frounding-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-O2",
]

EXPECTED_MUTANTS = (
    (1, "SIGN_LO", "CERT_ERR_SIGN_LO"),
    (2, "SIGN_HI", "CERT_ERR_SIGN_HI"),
    (3, "GAP", "CERT_ERR_GAP"),
    (4, "SLOPE", "CERT_ERR_SLOPE"),
    (5, "RESIDUAL", "CERT_ERR_RESIDUAL"),
    (6, "BARRIER", "CERT_ERR_BARRIER"),
    (7, "CHOLESKY_MU1", "CERT_ERR_CHOLESKY_MU1"),
    (8, "CHOLESKY_MU2", "CERT_ERR_CHOLESKY_MU2"),
    (9, "BESSEL_COMPLETENESS", "CERT_ERR_BESSEL_COMPLETENESS"),
    (10, "DIPOLE+COVER_GAP", "CERT_ERR_DIPOLE+CERT_ERR_COVER_GAP"),
)

MUTANT_LINE_RE = re.compile(
    r"^\s*Test\s+(\d+)\s+\((.+?)\)\s*:\s*CTRL=(\S+)\s+SAB=(\S+)\s+\(([^)]+)\)\s+\((\S+)\)\s*$"
)
BOX_LINE_RE = re.compile(
    r"^BOX\s+(\d+)\s+\[\s*(\d+)/80,\s*(\d+)/80\]:\s+status=(\S+)\s+"
    r".*?\bmu2<=(\S+)\s+\(([^)]+)\)\s+"
    r"gap>=(\S+)\s+\(([^)]+)\)\s+"
    r"slope<=(\S+)\s+\(([^)]+)\)\s+"
    r".*?\bphi_bar>=(\S+)\s+\(([^)]+)\)$"
)


def _compile_binary(out_dir, tag):
    os.makedirs(out_dir, exist_ok=True)
    bin_path = os.path.join(out_dir, f"ah_cert_O2_{tag}")
    cmd = ["gcc"] + CFLAGS + ["-o", bin_path, SRC_C]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        sys.stderr.write(res.stderr)
        raise SystemExit(f"gcc compilation failed (rc={res.returncode})")
    return bin_path


def _run_unsabotaged_control(bin_path):
    """Run an unsabotaged positive control (--box 0) and verify it passes."""
    ctrl = subprocess.run(
        [bin_path, "--box", "0"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if ctrl.returncode != 0:
        raise SystemExit(
            f"unsabotaged positive control failed (rc={ctrl.returncode}):\n"
            f"{ctrl.stdout}\n{ctrl.stderr}"
        )
    required_markers = (
        "BESSEL SPECTRUM CERTIFIED:",
        "BOX  0 [ 64/80,  65/80]: status=OK",
    )
    for marker in required_markers:
        if marker not in ctrl.stdout:
            raise SystemExit(f"unsabotaged control missing marker {marker!r}")
    if "FAIL" in ctrl.stdout:
        raise SystemExit(f"unsabotaged control emitted FAIL:\n{ctrl.stdout}")
    return ctrl


def _verify_sabotage_mutants(bin_path, emit_stdout=True):
    """Run all 10 paired negative-control sabotage mutants and assert every mutant rejects."""
    proc = subprocess.run(
        [bin_path, "--sabotage"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if emit_stdout and proc.stdout:
        sys.stdout.write(proc.stdout)
        sys.stdout.flush()
    if proc.stderr:
        sys.stderr.write(proc.stderr)
    if proc.returncode != 0:
        raise SystemExit(f"sabotage suite failed (rc={proc.returncode})")
    if "SABOTAGE SUMMARY: 10/10 PAIRED TESTS PASSED" not in proc.stdout:
        raise SystemExit("sabotage summary did not confirm 10/10 paired tests passed")
    if "ALL WP67 SABOTAGE CHECKS PASSED" not in proc.stdout:
        raise SystemExit("sabotage output missing final pass line")

    seen = {}
    for line in proc.stdout.splitlines():
        m = MUTANT_LINE_RE.match(line)
        if not m:
            continue
        idx = int(m.group(1))
        label = m.group(2).strip()
        ctrl_state = m.group(3)
        sab_state = m.group(4)
        reason = m.group(5)
        ok_tag = m.group(6)
        seen[idx] = (label, ctrl_state, sab_state, reason, ok_tag)

    for idx, exp_reason, exp_cert_err in EXPECTED_MUTANTS:
        if idx not in seen:
            raise SystemExit(f"missing sabotaged mutant Test {idx} ({exp_cert_err})")
        label, ctrl_state, sab_state, reason, ok_tag = seen[idx]
        if ctrl_state != "PASS":
            raise SystemExit(
                f"unsabotaged control for Test {idx} ({label}) failed: CTRL={ctrl_state}"
            )
        mutant_rejected = (
            1
            if (sab_state == "REJECTED" and reason == exp_reason and ok_tag == "OK")
            else 0
        )
        if mutant_rejected == 0 or sab_state == "PASS" or reason == "OK":
            raise SystemExit(
                f"sabotaged mutant Test {idx} ({label}) did not fail with expected "
                f"{exp_cert_err}: SAB={sab_state} reason={reason} ok={ok_tag}"
            )

    if sorted(seen.keys()) != list(range(1, 11)):
        raise SystemExit(f"expected 10 sabotaged mutants 1..10, got {sorted(seen.keys())}")
    return proc.returncode


def _run_point_job(bin_path, job_args, label):
    proc = subprocess.run(
        [bin_path] + job_args,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"point job {label} failed (rc={proc.returncode}): {proc.stdout}\n{proc.stderr}"
        )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    if len(lines) != 2:
        raise RuntimeError(f"point job {label} emitted {len(lines)} lines, expected 2")
    if not lines[0].startswith("BESSEL SPECTRUM CERTIFIED:"):
        raise RuntimeError(f"point job {label} missing Bessel header: {lines[0]!r}")
    if "status=OK" not in lines[1]:
        raise RuntimeError(f"point job {label} did not pass: {lines[1]!r}")
    return lines[0], lines[1]


def _run_points_parallel(bin_path):
    """Run --point 0..3 and --crossing in parallel across 5 workers and stitch byte-identically."""
    jobs = [
        (["--point", "0"], "POINT 0"),
        (["--point", "1"], "POINT 1"),
        (["--point", "2"], "POINT 2"),
        (["--point", "3"], "POINT 3"),
        (["--crossing"], "CROSSING"),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(_run_point_job, bin_path, jargs, lbl) for jargs, lbl in jobs]
        results = [fut.result() for fut in futs]

    header = results[0][0]
    body_lines = []
    for idx, (hdr, line) in enumerate(results):
        if hdr != header:
            raise SystemExit(f"Bessel header mismatch on point job {idx}")
        if idx < 4 and not line.startswith(f"POINT {idx} "):
            raise SystemExit(f"unexpected point line for index {idx}: {line!r}")
        if idx == 4 and not line.startswith("CROSSING [12626/10000, 12628/10000]:"):
            raise SystemExit(f"unexpected crossing line: {line!r}")
        body_lines.append(line)

    out_lines = [header] + body_lines + ["ALL WP67 POINT CERTIFICATIONS PASSED"]
    return "\n".join(out_lines) + "\n"


def _run_shard_job(bin_path, shard_idx, n_shards):
    proc = subprocess.run(
        [bin_path, "--shard", str(shard_idx), str(n_shards)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"shard {shard_idx}/{n_shards} failed (rc={proc.returncode}): "
            f"{proc.stdout}\n{proc.stderr}"
        )
    if f"SHARD {shard_idx}/{n_shards} PASSED" not in proc.stdout:
        raise RuntimeError(f"shard {shard_idx}/{n_shards} missing PASSED footer")
    return proc.stdout


def _run_boxes64_parallel(bin_path):
    """Run 16 shards in parallel and stitch canonical 64-box output byte-identically."""
    n_shards = 16
    workers = max(1, min(12, os.cpu_count() or 4))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_shard_job, bin_path, k, n_shards) for k in range(n_shards)]
        shard_outs = [fut.result() for fut in futs]

    header = None
    boxes = {}
    for k, out in enumerate(shard_outs):
        lines = out.splitlines()
        if not lines or not lines[0].startswith("BESSEL SPECTRUM CERTIFIED:"):
            raise SystemExit(f"shard {k}/16 missing Bessel header")
        if header is None:
            header = lines[0]
        elif lines[0] != header:
            raise SystemExit(f"Bessel header mismatch on shard {k}/16")
        for ln in lines[1:]:
            if not ln.startswith("BOX "):
                continue
            m = BOX_LINE_RE.match(ln)
            if not m:
                raise SystemExit(f"malformed BOX line in shard {k}/16: {ln!r}")
            j = int(m.group(1))
            lo_num = int(m.group(2))
            hi_num = int(m.group(3))
            status = m.group(4)
            if status != "OK":
                raise SystemExit(f"BOX {j} did not pass: status={status}")
            if lo_num != 64 + j or hi_num != 65 + j:
                raise SystemExit(
                    f"BOX {j} rational interval mismatch: [{lo_num}/80, {hi_num}/80]"
                )
            if j in boxes:
                raise SystemExit(f"duplicate BOX {j}")
            boxes[j] = (
                ln,
                m.group(5),
                m.group(6),
                m.group(7),
                m.group(8),
                m.group(9),
                m.group(10),
                m.group(11),
                m.group(12),
            )

    if sorted(boxes.keys()) != list(range(64)):
        raise SystemExit(f"incomplete 64-box cover: got {len(boxes)} boxes")

    max_mu2 = max(
        ((float.fromhex(v[2]), v[1], v[2]) for v in boxes.values()),
        key=lambda t: t[0],
    )
    min_gap = min(
        ((float.fromhex(v[4]), v[3], v[4]) for v in boxes.values()),
        key=lambda t: t[0],
    )
    max_slope = max(
        ((float.fromhex(v[6]), v[5], v[6]) for v in boxes.values()),
        key=lambda t: t[0],
    )
    min_phi = min(
        ((float.fromhex(v[8]), v[7], v[8]) for v in boxes.values()),
        key=lambda t: t[0],
    )
    if not (max_mu2[0] < 1.0 and min_gap[0] >= 0.60 and max_slope[0] < 0.0 and min_phi[0] > 0.0):
        raise SystemExit("uniform cover thresholds violated")

    out_lines = [
        header,
        "COVER CONTINUITY CERTIFIED: 64 exact rational intervals [(64+j)/80, (65+j)/80] covering [4/5, 8/5]",
    ]
    out_lines.extend(boxes[j][0] for j in range(64))
    out_lines.append(
        f"UNIFORM COVER SUMMARY [4/5, 8/5]: "
        f"max_mu2<={max_mu2[1]} ({max_mu2[2]}) (<1), "
        f"min_gap>={min_gap[1]} ({min_gap[2]}) (>=0.60), "
        f"max_slope<={max_slope[1]} ({max_slope[2]}) (<0), "
        f"min_phi_barrier>={min_phi[1]} ({min_phi[2]})"
    )
    return "\n".join(out_lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description="Compile and replay code/ah_cert.c")
    ap.add_argument(
        "--mode",
        choices=("points", "sabotage", "boxes64", "selftest"),
    )
    ap.add_argument(
        "--selftest",
        action="store_true",
        help="Run unsabotaged positive control and 10/10 sabotage mutant assertions",
    )
    ap.add_argument("--out", required=True, help="Writable directory for compiled binary")
    args = ap.parse_args()

    mode = "selftest" if args.selftest else args.mode
    if not mode:
        ap.error("one of --mode or --selftest is required")

    bin_path = _compile_binary(args.out, mode)

    if mode == "points":
        sys.stdout.write(_run_points_parallel(bin_path))
        sys.stdout.flush()
        return 0
    if mode == "sabotage":
        _run_unsabotaged_control(bin_path)
        return _verify_sabotage_mutants(bin_path, emit_stdout=True)
    if mode == "selftest":
        _run_unsabotaged_control(bin_path)
        rc = _verify_sabotage_mutants(bin_path, emit_stdout=True)
        print(
            "SELFTEST_PASS: unsabotaged positive control passed; "
            "10/10 sabotaged mutants rejected with exact expected CERT_ERR_* status"
        )
        return rc
    if mode == "boxes64":
        sys.stdout.write(_run_boxes64_parallel(bin_path))
        sys.stdout.flush()
        return 0
    raise SystemExit(f"unsupported mode: {mode}")


if __name__ == "__main__":
    sys.exit(main())
