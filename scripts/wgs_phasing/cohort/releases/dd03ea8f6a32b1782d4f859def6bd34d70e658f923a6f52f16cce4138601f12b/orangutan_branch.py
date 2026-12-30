"""Add JOS3C1 native assembly products to the recovered December 3 production DAG."""
import copy
from pathlib import Path
import sys


def add_tasks(plan, release):
    release = Path(release).resolve()
    code = Path(__file__).resolve().parent
    donor = "JOS3C1"
    final = plan.tasks["spec_final_" + donor]
    owner = {k: final["request"][k] for k in
             ("sample","version","species","sex","reference","reference_manifest")}
    profiles = plan.manifest["cohort_references"]["orangutan"]
    # Publish the independent original READ-only stream even if a source file is missing.
    if "spec_core_" + donor not in plan.tasks:
        def to_core(value):
            if isinstance(value, str):
                return value.replace("_final_" + donor, "_core_" + donor)
            if isinstance(value, list):
                return [to_core(item) for item in value]
            if isinstance(value, dict):
                return {k:to_core(v) for k,v in value.items()}
            return value
        for key, entry in list(plan.tasks.items()):
            if key in ("spec_final_" + donor, "phase_final_" + donor) or key.startswith("compose_final_" + donor + "_"):
                core = to_core(copy.deepcopy(entry))
                plan.tasks[core["id"]] = core

    def register(task_id, operation, additions, deps):
        req = {**owner, "operation":operation, "source_config":str(code/"josephine_source.json"), **additions}
        output = plan.out(task_id)
        command = [sys.executable, str(code/"production_orangutan.py"), "--request",
                   str(output.parent/"request.json"), "--out",str(output), "--release",str(release)]
        return plan.add(task_id, "orangutan_assembly", req, deps, resource="compose", command=command)

    shards = {}
    parts = {}
    for chrom in profiles["autosomes"]:
        sid = register("standardize_JOS3C1_" + chrom, "standardize", {"chrom":chrom}, ["reference_orangutan"])
        shards[chrom] = sid
        cid = "call_JOS3C1_" + chrom
        pid = register("assembly_JOS3C1_" + chrom, "assembly",
                       {"chrom":chrom, "source_shard":plan.artifact(sid), "call_artifact":plan.artifact(cid)}, [sid,cid])
        parts[chrom] = pid
    register("assembly_genotypes_JOS3C1", "gather",
             {"shards":{c:plan.artifact(k) for c,k in shards.items()}},list(shards.values()))
    # Old phase_spec generates the genotype-complete unphased X placeholder.
    final["request"]["aux_artifacts"]["ASSEMBLY"] = {c:plan.artifact(k) for c,k in parts.items()}
    final["optional_deps"].extend(parts.values())
    return plan
