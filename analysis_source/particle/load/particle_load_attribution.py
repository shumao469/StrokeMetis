from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"H:\卒中血液代谢\StrokeMetis_Contrast_20261202")
TASK = ROOT / "60_particle_load_attribution_20261211"
DATA = Path(r"H:\卒中血液代谢\全代谢GWAS系统筛选_20261008")
LD = Path(r"H:\卒中血液代谢\完整GWAS统一LD与MR_20261009\LD")
BASE_LAMBDA = Path(r"H:\卒中血液代谢\机制深化_20261102\协方差受控恢复_20261105\analysis\all114_lambda_estimates.json")
LEGACY = Path(r"H:\卒中血液代谢\机制深化_20261102\协方差受控恢复_20261105\analysis\code\legacy_lambda_original.py")
MVMR_R = Path(r"H:\卒中血液代谢\机制深化_20261102\协方差受控恢复_20261105\followon\code\official_MVMR_0.4.9\R")
COHORTS = ("EstBB", "UKBB")
CUTS = (0.25, 0.5, 1.0)
PARTICLE = {
    "HDL_C": "HDL_P",
    "L_VLDL_FC_pct": "L_VLDL_P",
    "M_HDL_CE": "M_HDL_P",
    "M_HDL_C": "M_HDL_P",
    "M_HDL_L": "M_HDL_P",
    "S_HDL_PL_pct": "S_HDL_P",
    "S_VLDL_CE_pct": "S_VLDL_P",
    "XS_VLDL_FC_pct": "XS_VLDL_P",
}
CANDIDATES = tuple(PARTICLE)
TRAITS = tuple(dict.fromkeys((*CANDIDATES, *PARTICLE.values(), "ApoB", "Total_TG")))
PAIRS = tuple(sorted({tuple(sorted((a, p))) for a, p in PARTICLE.items()} |
                     {tuple(sorted((p, c))) for p in PARTICLE.values() for c in ("ApoB", "Total_TG")}))
EXPECTED_ROWS = {"EstBB": 26173594, "UKBB": 95729866}
KEYS = ("chromosome", "base_pair_location", "effect_allele", "other_allele")
COLUMNS = (*KEYS, "beta", "standard_error", "effect_allele_frequency", "info", "rsid")


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def write_json(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    os.replace(tmp, path)


def set_low_priority():
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes
        k = ctypes.WinDLL("kernel32", use_last_error=True)
        k.GetCurrentProcess.argtypes = []
        k.GetCurrentProcess.restype = wintypes.HANDLE
        k.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        k.SetPriorityClass.restype = wintypes.BOOL
        k.GetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.POINTER(ctypes.c_size_t), ctypes.POINTER(ctypes.c_size_t)]
        k.GetProcessAffinityMask.restype = wintypes.BOOL
        k.SetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.c_size_t]
        k.SetProcessAffinityMask.restype = wintypes.BOOL
        h = k.GetCurrentProcess()
        if not k.SetPriorityClass(h, 0x4000):
            raise RuntimeError(f"Could not set BelowNormal priority; winerror={ctypes.get_last_error()}")
        current, system = ctypes.c_size_t(), ctypes.c_size_t()
        if not k.GetProcessAffinityMask(h, ctypes.byref(current), ctypes.byref(system)):
            raise RuntimeError("Could not read process affinity")
        first = current.value & -current.value
        if not first or not k.SetProcessAffinityMask(h, first):
            raise RuntimeError("Could not pin scanner to one CPU")
        return {"priority": "BelowNormal", "cpu_cores": 1, "affinity_mask": first}
    raise RuntimeError("Expected Windows worker process")


def source_registry():
    manifest = pd.read_csv(DATA / "sources_498.csv", dtype=str)
    records = []
    for cohort in COHORTS:
        tag = "EST_" if cohort == "EstBB" else "UKBB_EUR_"
        cohort_manifest = manifest[manifest["study_tag"].str.startswith(tag)]
        for trait in TRAITS:
            match = cohort_manifest[cohort_manifest["trait"] == trait]
            if len(match) != 1:
                raise RuntimeError(f"Expected one source record for {cohort}/{trait}; found {len(match)}")
            accession = match.iloc[0]["study_accession"]
            audit_path = DATA / "exposure_instruments" / f"{accession}_full_scan_audit.json"
            audit = json.loads(audit_path.read_text(encoding="utf-8-sig"))
            raw = Path(audit["source"])
            if not raw.is_file():
                raise FileNotFoundError(f"Frozen full-GWAS source absent: {raw}")
            if int(audit["rows_scanned"]) != EXPECTED_ROWS[cohort] or not audit["gzip_CRC_to_EOF"] or not audit["publisher_MD5_pass"]:
                raise RuntimeError(f"Source audit did not pass for {accession}")
            if raw.stat().st_size != int(audit["source_bytes"]):
                raise RuntimeError(f"Source size changed since full scan audit: {accession}")
            records.append({"cohort": cohort, "trait": trait, "accession": accession,
                            "raw_path": str(raw), "raw_bytes": raw.stat().st_size,
                            "raw_sha256_audited": audit["sha256"], "audit_path": str(audit_path),
                            "audit_sha256": hashlib.sha256(audit_path.read_bytes()).hexdigest(),
                            "expected_rows": EXPECTED_ROWS[cohort]})
    return records


def selected_sets(estbb_records):
    accession_by_trait = {r["trait"]: r["accession"] for r in estbb_records if r["cohort"] == "EstBB"}
    result = {}
    for candidate in CANDIDATES:
        path = LD / f"{accession_by_trait[candidate]}_selected.csv"
        d = pd.read_csv(path, dtype={"rsid": str, "effect_allele": str, "other_allele": str})
        if "status" in d:
            d = d[d["status"].eq("selected")]
        d = d[["chromosome", "base_pair_location", "effect_allele", "other_allele", "rsid"]].copy()
        d["chromosome"] = pd.to_numeric(d["chromosome"], errors="raise").astype(int)
        d["base_pair_location"] = pd.to_numeric(d["base_pair_location"], errors="raise").astype(np.int64)
        if d.duplicated(list(KEYS)).any() or d["rsid"].duplicated().any():
            raise RuntimeError(f"Duplicate selected SNP identity for {candidate}")
        result[candidate] = d.to_dict("records")
    return result


def make_readers(records):
    readers = {}
    for rec in records:
        readers[rec["trait"]] = pd.read_csv(
            rec["raw_path"], sep="\t", usecols=list(COLUMNS), chunksize=25000,
            compression="gzip", dtype={"chromosome": "int64", "base_pair_location": "int64",
                                        "effect_allele": str, "other_allele": str, "beta": "float64",
                                        "standard_error": "float64", "effect_allele_frequency": "float64",
                                        "info": "float64", "rsid": str})
    return readers


def assert_aligned(frames):
    base = next(iter(frames.values()))
    for trait, frame in frames.items():
        if len(frame) != len(base):
            raise RuntimeError(f"Unequal row count in chunk for {trait}")
        for key in KEYS:
            if not np.array_equal(base[key].to_numpy(), frame[key].to_numpy()):
                raise RuntimeError(f"Exact full-key mismatch across exposure summaries: {trait}/{key}")


def scan_one_cohort(cohort, records, selections, legacy):
    group = [r for r in records if r["cohort"] == cohort]
    if len(group) != len(TRAITS):
        raise RuntimeError(f"Unexpected source count for {cohort}")
    readers = make_readers(group)
    try:
        pilot = {trait: next(reader, None) for trait, reader in readers.items()}
        if any(v is None for v in pilot.values()):
            raise RuntimeError(f"Empty source encountered in {cohort}")
        assert_aligned(pilot)
    finally:
        for reader in readers.values():
            reader.close()
    readers = make_readers(group)
    stats = {}
    selected_coord_to_candidates = {}
    for cand, rows in selections.items():
        for row in rows:
            key = (int(row["chromosome"]), int(row["base_pair_location"]))
            selected_coord_to_candidates.setdefault(key, set()).add(cand)
    wanted_coords = np.fromiter((c * 1_000_000_000 + p for c, p in selected_coord_to_candidates), dtype=np.int64)
    wanted_set = set(selected_coord_to_candidates)
    observed = {}
    scanned = 0
    started = time.time()
    last_write = scanned
    try:
        while True:
            frames = {trait: next(reader, None) for trait, reader in readers.items()}
            if all(v is None for v in frames.values()):
                break
            if any(v is None for v in frames.values()):
                raise RuntimeError(f"Unequal end-of-file across {cohort} exposure summaries")
            assert_aligned(frames)
            legacy.add_chunk(frames, PAIRS, CUTS, stats)
            base = next(iter(frames.values()))
            chrpos = base["chromosome"].to_numpy(dtype=np.int64) * 1_000_000_000 + base["base_pair_location"].to_numpy(dtype=np.int64)
            idx = np.flatnonzero(np.isin(chrpos, wanted_coords, assume_unique=False))
            for i in idx:
                coord = (int(base.iloc[i]["chromosome"]), int(base.iloc[i]["base_pair_location"]))
                if coord not in wanted_set:
                    continue
                key = (coord[0], coord[1], str(base.iloc[i]["effect_allele"]), str(base.iloc[i]["other_allele"]))
                if key in observed:
                    raise RuntimeError(f"Duplicate full variant key in selected instrument region: {key}")
                observed[key] = {trait: (float(frame.iloc[i]["beta"]), float(frame.iloc[i]["standard_error"]),
                                          str(frame.iloc[i]["effect_allele"]), str(frame.iloc[i]["other_allele"]),
                                          str(frame.iloc[i]["rsid"])) for trait, frame in frames.items()}
            scanned += len(base)
            if scanned - last_write >= 1_000_000:
                rate = scanned / max(time.time() - started, 1)
                remain = max(EXPECTED_ROWS[cohort] - scanned, 0) / max(rate, 1e-9)
                write_json(TASK / "progress.json", {
                    "stage": "genomewide_null_covariance_scan", "status": "running",
                    "updated": now(), "cohort": cohort, "traits_scanned_in_parallel": len(TRAITS),
                    "rows_per_source_scanned": scanned, "rows_per_source_expected": EXPECTED_ROWS[cohort],
                    "cohort_fraction": scanned / EXPECTED_ROWS[cohort], "rows_per_second": rate,
                    "estimated_seconds_remaining_current_cohort": remain,
                    "selected_instrument_variant_keys_seen": len(observed), "covariance_pairs": len(PAIRS),
                    "cutoffs": list(CUTS), "scientific_outcome_effects_started": False,
                    "automatic_retries": 0, "process_id": os.getpid()})
                last_write = scanned
    finally:
        for reader in readers.values():
            reader.close()
    if scanned != EXPECTED_ROWS[cohort]:
        raise RuntimeError(f"Unexpected complete scan rows for {cohort}: {scanned}")
    for rec in group:
        path = Path(rec["raw_path"])
        if path.stat().st_size != rec["raw_bytes"]:
            raise RuntimeError(f"Source changed during scan: {rec['accession']}")
    stat_rows = []
    for pair in PAIRS:
        for cut in CUTS:
            for chrom in range(1, 23):
                vec = stats.get((pair[0], pair[1], cut, chrom), np.zeros(6))
                stat_rows.append({"trait1": pair[0], "trait2": pair[1], "z_threshold": cut,
                                  "chromosome": chrom, "n": int(vec[0]), "A": float(vec[1]),
                                  "B": float(vec[2]), "C": float(vec[3])})
    write_json(TASK / f"{cohort}_null_Z_chromosome_statistics.json", {
        "cohort": cohort, "rows": stat_rows, "raw_rows_per_source": scanned,
        "exact_all_trait_full_key_alignment": True, "gzip_crc_to_eof_pass": True,
        "QC": "Copied from frozen legacy estimator: autosomal biallelic A/C/G/T SNVs, non-MHC chromosome 6, per-trait EAF 0.01-0.99 and INFO >=0.8, both |Z| below cutoff; no P or outcome filter.",
        "pairs": [list(x) for x in PAIRS], "cutoffs": list(CUTS)})
    # MLE is the exact previously frozen truncated bivariate-normal likelihood and quadrature.
    lambda_rows = []
    for pair in PAIRS:
        for cut in CUTS:
            values = np.array([[r[k] for k in ("n", "A", "B", "C")]
                               for r in stat_rows if r["trait1"] == pair[0] and r["trait2"] == pair[1] and r["z_threshold"] == cut], dtype=float)
            n, a, b, c = values.sum(axis=0)
            lam80 = legacy.estimate(int(n), float(a), float(b), float(c), float(cut), 80)
            lam120 = legacy.estimate(int(n), float(a), float(b), float(c), float(cut), 120)
            if abs(lam80 - lam120) >= 1e-5:
                raise RuntimeError(f"Quadrature check failed for {cohort}/{pair}/{cut}")
            lambda_rows.append({"cohort": cohort, "trait1": pair[0], "trait2": pair[1],
                                "z_threshold": cut, "n_null": int(n), "lambda_est": lam80,
                                "lambda_check_order120": lam120,
                                "quadrature_abs_difference": abs(lam80 - lam120),
                                "true_covariance_known": False, "independence_certified": False})
    write_json(TASK / f"{cohort}_new_particle_lambda_estimates.json", {"rows": lambda_rows, "lambda_cells": len(lambda_rows)})
    return observed, lambda_rows, scanned


def orient_observation(observed, ref):
    chrn, pos, ea, oa = int(ref["chromosome"]), int(ref["base_pair_location"]), str(ref["effect_allele"]), str(ref["other_allele"])
    direct = observed.get((chrn, pos, ea, oa))
    if direct is not None:
        return direct, 1
    reverse = observed.get((chrn, pos, oa, ea))
    if reverse is not None:
        return reverse, -1
    return None, 0


def main():
    TASK.mkdir(parents=True, exist_ok=True)
    resources = set_low_priority()
    spec = importlib.util.spec_from_file_location("legacy_lambda_original", LEGACY)
    legacy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(legacy)
    write_json(TASK / "progress.json", {"stage": "preflight", "status": "running", "updated": now(),
        "message": "Checking frozen GWAS audits and fixed instrument sets before scanning; no outcome data are used.",
        "worker": resources, "automatic_retries": 0, "scientific_outcome_effects_started": False,
        "planned_sources": len(TRAITS) * len(COHORTS)})
    records = source_registry()
    selections = selected_sets([r for r in records if r["cohort"] == "EstBB"])
    protocol = {"stage": "candidate_composition_vs_subclass_particle_conditional_strength",
                "created": now(), "candidate_particle_map": PARTICLE, "traits": list(TRAITS),
                "source_records": records, "source_sha_reused_from_verified_full_scan_audit": True,
                "candidate_instrument_sets": {k: {"path": str(LD / f"{next(r['accession'] for r in records if r['cohort']=='EstBB' and r['trait']==k)}_selected.csv"),
                    "n": len(v), "selection_source": "frozen EstBB single-trait LD-pruned list; no stroke-outcome selection"} for k, v in selections.items()},
                "pairs_newly_estimated": [list(x) for x in PAIRS], "covariance_cutoffs": list(CUTS),
                "baseline_lambda_file": str(BASE_LAMBDA), "baseline_lambda_reused_for": "candidate-ApoB, candidate-total-TG, ApoB-total-TG",
                "analysis_boundary": "Conditional strength only in this worker. No stroke outcome effect estimation until all model-specific covariance and F gates are evaluated.",
                "conditional_F_gate": "Official MVMR 0.4.9 strength_mvmr; each exposure F>=10 under all 3 covariance cutoffs; no PSD projection.",
                "sources": records, "cpu_policy": resources, "automatic_retries": 0, "GPU": False}
    write_json(TASK / "protocol.json", protocol)
    cov_rows = []
    lambda_by_cohort = {}
    observations_by_cohort = {}
    for cohort in COHORTS:
        write_json(TASK / "progress.json", {"stage": "genomewide_null_covariance_scan", "status": "running",
            "updated": now(), "cohort": cohort, "traits_scanned_in_parallel": len(TRAITS),
            "rows_per_source_scanned": 0, "rows_per_source_expected": EXPECTED_ROWS[cohort],
            "cohort_fraction": 0.0, "scientific_outcome_effects_started": False,
            "automatic_retries": 0, "process_id": os.getpid()})
        observed, lambdas, scanned = scan_one_cohort(cohort, records, selections, legacy)
        observations_by_cohort[cohort] = observed
        lambda_by_cohort[cohort] = {(tuple(sorted((r["trait1"], r["trait2"]))), float(r["z_threshold"])): r for r in lambdas}
    baseline_obj = json.loads(BASE_LAMBDA.read_text(encoding="utf-8-sig"))
    baseline = {(r["cohort"], tuple(sorted((r["trait1"], r["trait2"]))), float(r["z_threshold"])): r for r in baseline_obj["rows"]}
    manifest_rows = []
    for cohort in COHORTS:
        observed = observations_by_cohort[cohort]
        for cand, particle in PARTICLE.items():
            chosen = selections[cand]
            rows = []
            for ref in chosen:
                vals, flip = orient_observation(observed, ref)
                if vals is None:
                    continue
                exposures = [(cand, "candidate"), (particle, "particle"), ("ApoB", "ApoB"), ("Total_TG", "Total_TG")]
                row = {"rsid": ref["rsid"], "chromosome": int(ref["chromosome"]), "base_pair_location": int(ref["base_pair_location"]),
                       "effect_allele": ref["effect_allele"], "other_allele": ref["other_allele"]}
                for tr, label in exposures:
                    x = vals[tr]
                    beta, se = float(x[0]) * flip, float(x[1])
                    if not np.isfinite(beta) or not np.isfinite(se) or se <= 0:
                        row = None
                        break
                    row[f"bx_{label}"] = beta
                    row[f"sx_{label}"] = se
                if row is not None:
                    rows.append(row)
            model_id = f"{cohort}__{cand}"
            input_path = TASK / "mvmr_input" / f"{model_id}.csv"
            input_path.parent.mkdir(parents=True, exist_ok=True)
            with input_path.open("w", newline="", encoding="utf-8") as f:
                if rows:
                    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
                    writer.writeheader(); writer.writerows(rows)
            manifest_rows.append({"id": model_id, "cohort": cohort, "trait": cand, "particle": particle,
                                  "n_selected": len(chosen), "n_complete": len(rows),
                                  "coverage_fraction": len(rows) / max(len(chosen), 1),
                                  "input_path_windows": str(input_path),
                                  "input_path_wsl": "/mnt/h/" + str(input_path)[3:].replace("\\", "/"),
                                  "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest()})
            for cut in CUTS:
                pair_values = {}
                pairs_needed = [(cand, particle), (cand, "ApoB"), (cand, "Total_TG"),
                                (particle, "ApoB"), (particle, "Total_TG"), ("ApoB", "Total_TG")]
                for a, b in pairs_needed:
                    key = (cohort, tuple(sorted((a, b))), float(cut))
                    source = "new_full_GWAS_lambda"
                    val = lambda_by_cohort[cohort].get((tuple(sorted((a, b))), float(cut)))
                    if val is None:
                        val = baseline.get(key); source = "previously_frozen_114_lambda"
                    if val is None or val.get("boundary", False):
                        raise RuntimeError(f"Missing/boundary covariance cell {key}")
                    pair_values[tuple(sorted((a, b)))] = (float(val["lambda_est"]), source)
                order = [cand, particle, "ApoB", "Total_TG"]
                get = lambda a, b: pair_values[tuple(sorted((a, b)))][0]
                cov_rows.append({"id": model_id, "cohort": cohort, "trait": cand, "particle": particle,
                    "z_threshold": cut, "r12": get(order[0], order[1]), "r13": get(order[0], order[2]),
                    "r14": get(order[0], order[3]), "r23": get(order[1], order[2]),
                    "r24": get(order[1], order[3]), "r34": get(order[2], order[3]),
                    "pair_sources": json.dumps({"candidate_particle": pair_values[tuple(sorted((cand, particle)))][1],
                        "candidate_ApoB": pair_values[tuple(sorted((cand, "ApoB")))][1],
                        "candidate_Total_TG": pair_values[tuple(sorted((cand, "Total_TG")))][1],
                        "particle_ApoB": pair_values[tuple(sorted((particle, "ApoB")))][1],
                        "particle_Total_TG": pair_values[tuple(sorted((particle, "Total_TG")))][1],
                        "ApoB_Total_TG": pair_values[tuple(sorted(("ApoB", "Total_TG")))][1]}, ensure_ascii=False)})
    pd.DataFrame(manifest_rows).to_csv(TASK / "model_manifest.csv", index=False)
    pd.DataFrame(cov_rows).to_csv(TASK / "covariance_scenarios.csv", index=False)
    write_json(TASK / "progress.json", {"stage": "conditional_F", "status": "running", "updated": now(),
        "completed_scans": len(COHORTS), "planned_scans": len(COHORTS), "models": len(manifest_rows),
        "covariance_slots": len(cov_rows), "message": "Full scans complete; exact-allele complete-case exposure matrices assembled. Running official MVMR conditional-F diagnostics.",
        "scientific_outcome_effects_started": False, "automatic_retries": 0, "process_id": os.getpid()})
    rfile = TASK / "compute_conditional_F.R"
    rfile.write_text(R_CODE, encoding="utf-8")
    linux_out = "/mnt/h/" + str(TASK)[3:].replace("\\", "/")
    linux_r = "/mnt/h/" + str(rfile)[3:].replace("\\", "/")
    cmd = ["wsl.exe", "-d", "Ubuntu-22.04", "--", "Rscript", linux_r, linux_out]
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    (TASK / "conditional_F_R.stdout.log").write_text(proc.stdout, encoding="utf-8")
    (TASK / "conditional_F_R.stderr.log").write_text(proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        raise RuntimeError(f"Official R conditional-F stage failed ({proc.returncode}): {proc.stderr[-2000:]}")
    slots = pd.read_csv(TASK / "conditional_F_48_slots.csv")
    admitted = pd.read_csv(TASK / "conditional_F_model_admission.csv")
    if len(slots) != 48 or len(admitted) != 16 or not slots["status"].eq("computed").all():
        raise RuntimeError("Conditional-F dimensions/status did not pass freeze gate")
    all_f = []
    for col in ["F_candidate", "F_particle", "F_ApoB", "F_Total_TG"]:
        all_f.extend(slots[col].astype(float).tolist())
    freeze = {"stage": "composition_vs_particle_load_conditional_strength",
        "status": "complete_frozen", "created": now(),
        "candidate_particle_map": PARTICLE,
        "candidate_instruments": "Frozen EstBB single-trait LD-pruned sets; no outcome-based selection or re-clumping.",
        "exposure_order": ["candidate composition", "matched subclass particle concentration", "ApoB", "total TG"],
        "cohorts": list(COHORTS), "covariance_cutoffs": list(CUTS),
        "official_method": "MVMR 0.4.9 strength_mvmr with phenocov_mvmr sampling-error covariance; no PSD projection.",
        "new_covariance_pairs": len(PAIRS), "new_covariance_cells": sum(len(json.loads((TASK / f"{c}_new_particle_lambda_estimates.json").read_text(encoding="utf-8"))["rows"]) for c in COHORTS),
        "conditional_F_slots": len(slots), "models": len(admitted),
        "models_pass_all_three_covariance_cutoffs_by_cohort": int(admitted["admitted_all_scenarios_F10"].astype(bool).sum()),
        "minimum_F": float(min(all_f)), "max_F": float(max(all_f)),
        "per_model_admission": admitted.to_dict("records"),
        "stroke_outcome_effect_estimation": "not started in this stage; next step only for model/cohort cells admitted across all cutoffs and complete outcome harmonization.",
        "functional_evidence_boundary": "Genetic conditional-strength analysis does not substitute for particle-count-matched functional assays.",
        "automatic_retries": 0, "gpu_used": False,
        "files": ["protocol.json", "model_manifest.csv", "covariance_scenarios.csv", "conditional_F_48_slots.csv", "conditional_F_model_admission.csv"]}
    write_json(TASK / "freeze.json", freeze)
    write_json(TASK / "progress.json", {"stage": "conditional_F_frozen", "status": "complete_frozen", "updated": now(),
        "models": len(admitted), "conditional_F_slots": len(slots),
        "models_admitted": int(admitted["admitted_all_scenarios_F10"].astype(bool).sum()),
        "minimum_F": float(min(all_f)), "freeze": str(TASK / "freeze.json"),
        "scientific_outcome_effects_started": False, "automatic_retries": 0,
        "message": "Candidate composition has been conditioned on matched subclass particle concentration plus ApoB and total TG; only admitted model/cohort cells may advance."})


R_CODE = r'''args <- commandArgs(trailingOnly=TRUE); stopifnot(length(args)==1L); root <- args[[1]]
out <- root; official <- "/mnt/h/卒中血液代谢/机制深化_20261102/协方差受控恢复_20261105/followon/code/official_MVMR_0.4.9/R"
for(fn in c("format_function.R","phenocov_mvmr.R","strength_mvmr.R")) source(file.path(official,fn),encoding="UTF-8")
models <- read.csv(file.path(out,"model_manifest.csv"),check.names=FALSE,stringsAsFactors=FALSE)
covtab <- read.csv(file.path(out,"covariance_scenarios.csv"),check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(nrow(models)==16L,nrow(covtab)==48L); res<-list(); idx<-0L
for(i in seq_len(nrow(models))) { m<-models[i,]; d<-read.csv(m$input_path_wsl,check.names=FALSE,stringsAsFactors=FALSE)
 if(nrow(d)!=m$n_complete || anyDuplicated(d$rsid)) stop(paste("input count/ID mismatch",m$id))
 bx<-c("bx_candidate","bx_particle","bx_ApoB","bx_Total_TG"); sx<-c("sx_candidate","sx_particle","sx_ApoB","sx_Total_TG")
 X<-as.matrix(d[,bx,drop=FALSE]); S<-as.matrix(d[,sx,drop=FALSE]); storage.mode(X)<-"double"; storage.mode(S)<-"double"; n<-nrow(X)
 for(cut in c(0.25,0.5,1.0)) { idx<-idx+1L; cv<-covtab[covtab$id==m$id & abs(covtab$z_threshold-cut)<1e-12,,drop=FALSE]
  status<-"computed"; fvals<-rep(NA_real_,4); mineig<-NA_real_; err<-""
  tryCatch({ if(n<=5L) stop("too few instruments"); if(any(!is.finite(X))||any(!is.finite(S))||any(S<=0)) stop("invalid exposure inputs"); if(qr(X)$rank<4L) stop("rank-deficient exposure matrix"); if(nrow(cv)!=1L) stop("missing/duplicate covariance scenario")
   r4<-diag(4); r4[1,2]<-r4[2,1]<-cv$r12; r4[1,3]<-r4[3,1]<-cv$r13; r4[1,4]<-r4[4,1]<-cv$r14; r4[2,3]<-r4[3,2]<-cv$r23; r4[2,4]<-r4[4,2]<-cv$r24; r4[3,4]<-r4[4,3]<-cv$r34
   mineig<-min(eigen(r4,symmetric=TRUE,only.values=TRUE)$values); if(mineig<=1e-10) stop("covariance matrix is not positive definite")
   inp<-format_mvmr(BXGs=X,BYG=rep(0,n),seBXGs=S,seBYG=rep(1,n),RSID=d$rsid); covs<-phenocov_mvmr(r4,S); capture.output(F<-strength_mvmr(inp,gencov=covs)); fvals<-as.numeric(F[1,1:4]); if(any(!is.finite(fvals))) stop("non-finite F")
  },error=function(e){status<<-"not_estimable";err<<-conditionMessage(e)})
  res[[idx]]<-data.frame(id=m$id,cohort=m$cohort,trait=m$trait,particle=m$particle,z_threshold=cut,n=n,status=status,F_candidate=fvals[1],F_particle=fvals[2],F_ApoB=fvals[3],F_Total_TG=fvals[4],min_F=if(status=="computed")min(fvals) else NA_real_,all_exposures_F_ge_10=if(status=="computed")all(fvals>=10) else FALSE,min_covariance_eigenvalue=mineig,error=err,stringsAsFactors=FALSE)
 }
}
tab<-do.call(rbind,res); write.csv(tab,file.path(out,"conditional_F_48_slots.csv"),row.names=FALSE,na="")
ids<-unique(tab$id); adm<-do.call(rbind,lapply(ids,function(id){z<-tab[tab$id==id,,drop=FALSE]; good<-nrow(z)==3L&&all(z$status=="computed")&&all(z$all_exposures_F_ge_10); data.frame(id=id,cohort=z$cohort[1],trait=z$trait[1],particle=z$particle[1],covariance_scenarios=nrow(z),n_complete=z$n[1],min_F_candidate=if(all(z$status=="computed"))min(z$F_candidate) else NA_real_,min_F_particle=if(all(z$status=="computed"))min(z$F_particle) else NA_real_,min_F_ApoB=if(all(z$status=="computed"))min(z$F_ApoB) else NA_real_,min_F_Total_TG=if(all(z$status=="computed"))min(z$F_Total_TG) else NA_real_,admitted_all_scenarios_F10=good,stringsAsFactors=FALSE)}))
write.csv(adm,file.path(out,"conditional_F_model_admission.csv"),row.names=FALSE,na=""); cat("CONDITIONAL_F_SLOTS",nrow(tab),"COMPUTED",sum(tab$status=="computed"),"ALL_F10_SLOTS",sum(tab$all_exposures_F_ge_10),"MODELS_ADMITTED",sum(adm$admitted_all_scenarios_F10),"\n")
'''


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        TASK.mkdir(parents=True, exist_ok=True)
        write_json(TASK / "ALERT.json", {"at": now(), "status": "stopped_no_retry", "error": str(exc),
            "traceback": traceback.format_exc(), "automatic_retries": 0})
        write_json(TASK / "progress.json", {"stage": "stopped_pre_freeze", "status": "stopped_no_retry",
            "updated": now(), "error": str(exc), "alert": str(TASK / "ALERT.json"), "automatic_retries": 0})
        raise
