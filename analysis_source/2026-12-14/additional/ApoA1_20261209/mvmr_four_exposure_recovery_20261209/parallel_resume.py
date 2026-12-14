"""Checkpoint-aware parallel continuation for the frozen ApoA-I MVMR batch.

This changes scheduling only. Each eligible matrix slot is executed once, with
the frozen inputs, official R wrapper, jackknife CI and one-thread-per-R job.
"""
import concurrent.futures
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import threading
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import psutil

ROOT = Path(r"H:\卒中血液代谢\StrokeMetis_ApoA1_20261209")
OUT = ROOT / "mvmr_four_exposure_recovery_20261209"
PREP = ROOT / "four_exposure_full_union"
CHR = ROOT / "covariance_chr_uncertainty_20261209"
MATRIX = ROOT / "apoa1_42_estimates_30_matrices.json"
ORIGINAL = OUT / "wait_and_run.py"
PROTOCOL = OUT / "protocol.json"
PROTOCOL_FREEZE = OUT / "protocol_freeze.json"
PAR_PROTOCOL = OUT / "parallel_protocol.json"
PAR_FREEZE = OUT / "parallel_protocol_freeze.json"
HANDOFF_EVENT = OUT / "parallel_handoff_event.json"
WORKERS = 3
TRAITS = ("HDL_C", "M_HDL_C", "M_HDL_CE", "M_HDL_L", "S_HDL_PL_pct")
LOCK = threading.Lock()
ACTIVE = set()


def now():
    return datetime.now().astimezone().isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def save(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as stream:
        json.dump(obj, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def linux(path):
    path = Path(path).resolve()
    return "/mnt/" + path.drive[0].lower() + path.as_posix()[2:]


def identity():
    proc = psutil.Process(os.getpid())
    return {"pid": proc.pid, "process_create_time": proc.create_time()}


def write_status(state, completed, total=30, **extra):
    save(OUT / "status.json", {
        "updated_at": now(), "state": state, "no_automatic_retries": True,
        "execution_mode": "parallel_cpu_3_workers", **identity(),
        "completed_slots": completed, "total_slots": total, **extra,
    })


def verify_base():
    protocol = read(PROTOCOL)
    frozen = read(PROTOCOL_FREEZE)
    assert sha(PROTOCOL) == frozen["protocol_sha256"]
    assert sha(ORIGINAL) == frozen["worker_sha256"] == protocol["worker_sha256"]
    matrix_freeze = read(ROOT / "final_freeze.json")
    assert sha(MATRIX) == matrix_freeze["sha256"] == protocol["matrix_sha256"]
    for path, digest in protocol["source_files"].items():
        assert sha(path) == digest, f"Frozen source changed: {path}"

    par_protocol = read(PAR_PROTOCOL)
    par_freeze = read(PAR_FREEZE)
    assert sha(PAR_PROTOCOL) == par_freeze["protocol_sha256"]
    assert sha(__file__) == par_freeze["runner_sha256"] == par_protocol["runner_sha256"]
    assert par_protocol["base_protocol_freeze_sha256"] == sha(PROTOCOL_FREEZE)
    assert par_protocol["matrix_sha256"] == sha(MATRIX)
    assert par_protocol["workers"] == WORKERS
    assert par_protocol["science_changes"] is False
    assert par_protocol["automatic_retries"] == 0
    assert HANDOFF_EVENT.is_file()

    prep_audit = read(PREP / "independent_prep_audit.json")
    admission = read(OUT / "admission_freeze.json")
    assert prep_audit["all_10_verified"] is True and len(prep_audit["rows"]) == 10
    assert admission["prep_audit_sha256"] == sha(PREP / "independent_prep_audit.json")
    assert admission["chr_freeze_sha256"] == sha(CHR / "freeze.json")
    sources = admission["inputs"]
    assert len(sources) == 10
    for source in sources:
        p = Path(source["input_path"])
        assert p.is_file() and sha(p) == source["input_sha256"]
        assert sha(Path(source["input_path"]).parent / "freeze.json") == source["freeze_sha256"]

    chrf = read(CHR / "freeze.json")
    assert chrf["state"] == "chromosome_sensitivity_complete"
    assert sha(CHR / "summary.json") == chrf["summary_sha256"]
    assert sha(CHR / "protocol.json") == chrf["protocol_sha256"]
    for cohort in ("EstBB", "UKBB"):
        cf = CHR / f"{cohort}_freeze.json"
        row = read(cf)
        assert sha(cf) == chrf[f"{cohort}_freeze_sha256"]
        assert row["eof_and_full_estimate_agreement"]
        assert sha(CHR / f"{cohort}_chromosome_fits.json") == row["fits_sha256"]
        assert sha(CHR / f"{cohort}_chromosome_statistics.json") == row["stats_sha256"]
    return protocol, admission, read(MATRIX)["matrices"]


def parse_result(jid, result_path, input_sha):
    result = read(result_path)
    assert result["complete"] is True and result["any_failed"] is False
    assert len(result["jobs"]) == 1 and result["jobs"][0]["job_id"] == jid
    row = result["jobs"][0]
    assert row["k"] == 4 and len(row["result"]) == 4
    assert row["ci_method"] == "jackknife"
    fs = [float(item["conditional_F"]) for item in row["result"]]
    assert all(math.isfinite(value) for value in fs)
    return {
        "job_id": jid, "state": "estimated_exploratory",
        "input_sha256": input_sha, "result_sha256": sha(result_path),
        "minimum_conditional_F": min(fs),
        "conditional_F_below_10": min(fs) < 10,
        "covariance_uncertainty_propagated": False,
    }


def safe_existing_result(jid, input_sha):
    result_path = OUT / f"{jid}_result.json"
    freeze_path = OUT / f"{jid}_freeze.json"
    if freeze_path.exists():
        frozen = read(freeze_path)
        assert frozen["job_id"] == jid and frozen["input_sha256"] == input_sha
        assert frozen["result_sha256"] == sha(result_path)
        return frozen
    if result_path.exists():
        # A result may have reached disk as the old controller was stopped,
        # before it wrote its per-slot freeze. Accept only a complete valid result.
        try:
            item = parse_result(jid, result_path, input_sha)
            save(freeze_path, {"at": now(), **item})
            return item
        except Exception:
            return None
    return None


def make_job(matrix_row, source):
    return {"jobs": [{
        "job_id": matrix_row["job_id"],
        "input_csv": linux(source["input_path"]),
        "pcor": matrix_row["matrix"],
        "pcor_traits": matrix_row["traits"],
        "covariance_label": "estimated_null_score_correlation_conditional",
        "ci_method": "jackknife",
    }]}


def run_one(matrix_row, source, chromosome_sensitivity):
    jid = matrix_row["job_id"]
    input_path = Path(source["input_path"])
    assert sha(input_path) == source["input_sha256"]
    job_path = OUT / f"{jid}_job.json"
    result_path = OUT / f"{jid}_result.json"
    job = make_job(matrix_row, source)
    if job_path.exists():
        try:
            assert read(job_path) == job
        except Exception:
            archive = job_path.with_name(job_path.name + ".handoff_mismatch_" + datetime.now().strftime("%H%M%S"))
            os.replace(job_path, archive)
            save(job_path, job)
    else:
        save(job_path, job)
    assert not result_path.exists(), f"Refusing to overwrite result: {jid}"
    with LOCK:
        ACTIVE.add(jid)
    try:
        proc = subprocess.run(
            ["wsl", "--exec", "env", "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1",
             "MKL_NUM_THREADS=1", "Rscript", linux(Path(r"H:\卒中血液代谢\机制深化_20261102\code\stageE_qhet_batch.R")),
             linux(job_path), linux(result_path)],
            capture_output=True, text=True, encoding="utf-8", errors="replace")
        (OUT / f"{jid}_stdout.log").write_text(proc.stdout, encoding="utf-8")
        (OUT / f"{jid}_stderr.log").write_text(proc.stderr, encoding="utf-8")
        if proc.returncode != 0:
            raise RuntimeError(f"No retry for failed slot {jid}; exit={proc.returncode}; {proc.stderr[-1500:]}")
        item = parse_result(jid, result_path, source["input_sha256"])
        item["chromosome_sensitivity"] = chromosome_sensitivity
        save(OUT / f"{jid}_freeze.json", {"at": now(), **item})
        return item
    finally:
        with LOCK:
            ACTIVE.discard(jid)


def main():
    started = time.monotonic()
    protocol, admission, matrices = verify_base()
    assert len(matrices) == 30
    sources = {(row["cohort"], row["target"]): row for row in admission["inputs"]}
    chromrows = {}
    chromfit = {
        "EstBB": read(CHR / "EstBB_chromosome_fits.json")["matrices"],
        "UKBB": read(CHR / "UKBB_chromosome_fits.json")["matrices"],
    }
    for row in matrices:
        key = (row["cohort"], row["target"], row["cut"])
        if key not in chromrows:
            matches = [x for x in chromfit[row["cohort"]]
                       if x["target"] == row["target"] and x["threshold"] == row["cut"]]
            assert len(matches) == 22
            chromrows[key] = {
                "eligible_omissions": sum(bool(x["eligible"]) for x in matches),
                "minimum_omission_eigenvalue": min(float(x["min_eigenvalue"]) for x in matches),
            }

    outcomes = {}
    pending = []
    for row in matrices:
        eig = float(np.linalg.eigvalsh(np.asarray(row["matrix"], dtype=float)).min())
        assert abs(eig - float(row["min_eigenvalue"])) < 1e-10
        jid = row["cohort"] + "__" + row["target"] + "__" + str(row["cut"]).replace(".", "_")
        row["job_id"] = jid
        if not row["eligible"]:
            outcomes[jid] = {
                "job_id": jid, "state": "skipped_noneligible_unprojected_covariance",
                "min_eigenvalue": eig,
                "chromosome_sensitivity": chromrows[(row["cohort"], row["target"], row["cut"])],
            }
            continue
        source = sources[(row["cohort"], row["target"])]
        item = safe_existing_result(jid, source["input_sha256"])
        if item is not None:
            item["chromosome_sensitivity"] = chromrows[(row["cohort"], row["target"], row["cut"])]
            outcomes[jid] = item
        else:
            pending.append((row, source, chromrows[(row["cohort"], row["target"], row["cut"])]))

    # Preserve an incomplete result from the interrupted in-flight slot. It is
    # never consumed as input; its slot is run once to a frozen result below.
    interrupted = []
    for row, source, _ in pending:
        jid = row["job_id"]
        result_path = OUT / f"{jid}_result.json"
        if result_path.exists():
            try:
                item = parse_result(jid, result_path, source["input_sha256"])
                item["chromosome_sensitivity"] = chromrows[(row["cohort"], row["target"], row["cut"])]
                save(OUT / f"{jid}_freeze.json", {"at": now(), **item})
                outcomes[jid] = item
                continue
            except Exception:
                archive = result_path.with_name(result_path.name + ".interrupted_" + datetime.now().strftime("%H%M%S"))
                os.replace(result_path, archive)
                interrupted.append({"job_id": jid, "archived_result": str(archive), "sha256": sha(archive)})
    save(OUT / "parallel_handoff_runtime.json", {
        "at": now(), "state": "parallel_continuation_started",
        "handoff_event": read(HANDOFF_EVENT),
        "handoff_event_sha256": sha(HANDOFF_EVENT),
        "interrupted_or_salvaged": interrupted,
        "completed_before_handoff": sorted(jid for jid in outcomes if jid not in {x[0]["job_id"] for x in pending}),
        "pending_eligible_slots": [x[0]["job_id"] for x in pending if x[0]["job_id"] not in outcomes],
        "workers": WORKERS, "automatic_retries": 0,
    })

    initial_completed = len(outcomes)
    write_status("running_parallel", initial_completed, active_jobs=[], workers=WORKERS,
                 elapsed_seconds=round(time.monotonic() - started, 1),
                 current_stage="checkpointed_parallel_mvmr")
    tasks = [(row, source, csen) for row, source, csen in pending if row["job_id"] not in outcomes]
    futures = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for row, source, csen in tasks:
            futures[pool.submit(run_one, row, source, csen)] = row["job_id"]
        unfinished = set(futures)
        while unfinished:
            done, unfinished = concurrent.futures.wait(
                unfinished, timeout=5, return_when=concurrent.futures.FIRST_COMPLETED)
            for future in done:
                jid = futures[future]
                outcomes[jid] = future.result()
            with LOCK:
                active = sorted(ACTIVE)
            write_status("running_parallel", len(outcomes), active_jobs=active, workers=WORKERS,
                         elapsed_seconds=round(time.monotonic() - started, 1),
                         current_stage="checkpointed_parallel_mvmr")

    ordered = []
    for row in matrices:
        jid = row["job_id"]
        if jid not in outcomes:
            raise RuntimeError(f"Missing final slot: {jid}")
        ordered.append(outcomes[jid])
    summary = {
        "at": now(), "scope": "exploratory matched-instrument four-exposure covariance sensitivities",
        "no_confirmatory_multiple_testing_claim": True,
        "covariance_uncertainty_fully_propagated": False,
        "slots": ordered,
        "estimated": sum(x["state"] == "estimated_exploratory" for x in ordered),
        "skipped": sum(x["state"].startswith("skipped") for x in ordered),
        "weak_F": sum(x.get("conditional_F_below_10", False) for x in ordered),
        "execution_mode": "three_cpu_processes; one R thread each",
        "automatic_retries": 0,
        "science_protocol_sha256": sha(PROTOCOL),
    }
    save(OUT / "summary.json", summary)
    save(OUT / "freeze.json", {
        "at": now(), "protocol_sha256": sha(PROTOCOL),
        "admission_sha256": sha(OUT / "admission_freeze.json"),
        "summary_sha256": sha(OUT / "summary.json"),
        "parallel_protocol_sha256": sha(PAR_PROTOCOL),
        "parallel_handoff_event_sha256": sha(HANDOFF_EVENT),
        "parallel_runtime_sha256": sha(OUT / "parallel_handoff_runtime.json"),
        "state": "complete",
    })
    write_status("complete", 30, estimated=summary["estimated"], skipped=summary["skipped"],
                 weak_F=summary["weak_F"], workers=WORKERS,
                 elapsed_seconds=round(time.monotonic() - started, 1), active_jobs=[])


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "preflight":
        protocol, admission, matrices = verify_base()
        assert len(matrices) == 30 and len(admission["inputs"]) == 10
        print(json.dumps({"state": "preflight_pass", "matrix_slots": len(matrices),
                          "verified_inputs": len(admission["inputs"]),
                          "runner_sha256": sha(__file__), "at": now()}, ensure_ascii=False))
    else:
        try:
            main()
        except Exception as exc:
            with LOCK:
                active = sorted(ACTIVE)
            try:
                old_status = read(OUT / "status.json")
                completed = int(old_status.get("completed_slots", 0))
            except Exception:
                completed = 0
            write_status("failed_no_retry", completed,
                         error=str(exc), traceback=traceback.format_exc(), active_jobs=active,
                         workers=WORKERS, elapsed_seconds=None)
            raise
