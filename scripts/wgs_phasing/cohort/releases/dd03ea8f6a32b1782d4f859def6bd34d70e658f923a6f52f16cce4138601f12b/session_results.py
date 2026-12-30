"""Read donor publications and compact metrics for one production session."""
import csv
import hashlib
import io
import json
import os
import tempfile
from collections import Counter
from pathlib import Path


def load(path):
    return json.loads(Path(path).read_text())


def small_json(path):
    p = Path(path)
    if p.stat().st_size > 32 * 1024 * 1024:
        raise ValueError("Summary exceeds 32 MiB: "+str(p))
    return load(p)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def publish(path, text):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as f:
        f.write(text)
        tmp=Path(f.name)
    os.replace(tmp,path)


def inspect(task):
    """Report completed tasks using their own published output paths, including imports."""
    if task is None:
        return {"state":"not scheduled"}
    state = task["state"]
    result = {"state": state}
    if state not in {"complete","held"}:
        if task.get("error"):
            result["reason"] = task["error"]
        return result
    try:
        path = Path(task["artifact"])
        obj = small_json(path)
        request = task.get("request", {})
        prior = task.get("imported_from", {})
        if prior:
            require(hashlib.sha256(path.read_bytes()).hexdigest()==prior["sha256"],"Imported receipt checksum differs")
            result["imported_receipt"] = prior["artifact"]
        for key in ("sample","version","reference"):
            if key in request:
                require(obj.get(key)==request[key], "Completion receipt has different "+key)
        bound = obj.get("binding",{}).get("request",obj.get("request"))
        if bound is not None:
            require(all(bound.get(k)==v for k,v in prior.get("request",request).items()),"Task input binding differs")
        require(obj.get("status",obj.get("state")) in ("complete","completed","ready","held"),"Receipt is incomplete")
        result["receipt"] = str(path)
        if state=="held" or obj.get("state")=="held" or obj.get("population_status") in ("held","no_shared_phase","unavailable"):
            result.update(state="held",reason=obj.get("reason") or obj.get("held_reason") or obj.get("population_status") or "Held by producer")
        result["outputs"] = obj.get("outputs",{})
        for key in ("phase_sites","phase_blocks","records","selected_model","population_status","selected_contigs","omitted_contigs"):
            if key in obj:
                result[key] = obj[key]
    except (OSError,ValueError,KeyError,TypeError) as exc:
        return {"state":"receipt error","reason":str(exc)}
    return result


def dataset(item, required):
    if item["state"]!="complete":
        return {}
    paths = {}
    for key, aliases in required.items():
        path=next((item["outputs"].get(name) for name in aliases if item["outputs"].get(name)),None)
        if not path or not Path(path).is_file() or Path(path).stat().st_size==0:
            item.update(state="output error",reason=f"Missing published {key} at {path}")
            return {}
        paths[key]=path
    return paths


def phase(task):
    item = inspect(task)
    outputs=dataset(item,{"vcf":["vcf"],"index":["csi","vcf_index"],"summary":["summary"]})
    if outputs:
        try:
            metric=small_json(outputs["summary"])
            req=task["request"]
            require(metric.get("sample")==req["sample"] and metric.get("version")==req["version"],
                    "Gathered phase summary owner differs")
            counts=metric["total"]
            item.update(phased_sites=counts["phased_sites"],records=counts["records"],blocks=counts["blocks"],
                        native_nuclear_complete=metric["complete_nuclear"],omitted_contigs=metric["omitted"])
            sources=Counter()
            for contig in metric["contigs"].values():
                sources.update(contig.get("sources",{}))
            item["phase_sources"] = dict(sources)
        except (ValueError,KeyError,TypeError,OSError) as exc:
            item.update(state="summary error",reason=str(exc))
    item["paths"]=outputs
    return item


def depth(task,aggregate):
    item=inspect(task)
    paths=dataset(item,{"coverage":["coverage_json"]})
    if paths:
        try:
            obj=small_json(paths["coverage"])
            req=task.get("imported_from",{}).get("request",task["request"])
            a=inspect(aggregate)
            origin=a.get("imported_receipt",a.get("receipt"))
            require(a["state"]=="complete" and req.get("aggregate_artifact") in (a.get("receipt"),origin),
                    "Coverage is missing the matching donor aggregate")
            require(obj.get("sample")==req["sample"] and obj.get("version")==req["version"],"Coverage owner mismatch")
            cov=obj["coverage"]
            require(cov["status"]=="measured" and cov["minimum_mapping_quality"]>=20
                    and cov["excluded_sam_flags"] & 3844==3844 and cov["overlapping_mates_counted_once"],
                    "Coverage filters or measurement status differ")
            autos=[v for v in cov["rows"] if v.get("region")=="AUTOSOMES"]
            require(len(autos)==1,"Coverage lacks a unique autosomal measurement")
            item["autosomal_mean_depth"]=autos[0]["mean_depth"]
            item["fraction_at_least"]=autos[0].get("fraction_at_least",{})
            item["paths"]=paths
        except (OSError,ValueError,KeyError,TypeError) as exc:
            item.update(state="summary error",reason=str(exc))
    return item


def write_report(root,state=None):
    root=Path(root)
    folder=root/"report"
    folder.mkdir(parents=True,exist_ok=True)
    if state is None:
        state=load(root/"state.json") if (root/"state.json").is_file() else {}
    tasks=state.get("tasks",{})
    manifest_path=root/"inputs/cohort_sources.json"
    roster=load(manifest_path).get("samples",{}) if manifest_path.is_file() else {}
    donors=sorted({t.get("request",{}).get("sample") for t in tasks.values()}-{None})
    result={"session":state.get("session"),"species":state.get("species"),"controller":state.get("controller_job"),
            "task_counts":dict(Counter(v["state"] for v in tasks.values())),"donors":{},"issues":[]}
    fields=["sample","role","aggregate","calls","autosomal_mean_depth","core","final","phased_sites","phase_blocks","total_records","phase_vcf","phase_index"]
    tab=io.StringIO()
    table=csv.DictWriter(tab,fieldnames=fields,delimiter="\t")
    table.writeheader()
    md=["# Donor results","",f"Session {result['session']} • {result['species']}","","| Donor | WGS calls | Autosomal depth | Core phase | Final phase | Phased sites | Blocks |",
        "|---|---|---:|---|---|---:|---:|"]
    for sample in donors:
        def get(prefix): return tasks.get(prefix+"_"+sample)
        calls=inspect(get("calls"))
        calls["paths"]=dataset(calls,{"vcf":["vcf"],"index":["vcf_index","csi"],"gvcf":["gvcf"],"gvcf_index":["gvcf_index"]})
        aggregate=inspect(get("aggregate"))
        aggregate["paths"]=dataset(aggregate,{"bam":["bam"]})
        cov=depth(get("coverage"),get("aggregate"))
        core=phase(get("phase_core"))
        final=phase(get("phase_final"))
        record=result["donors"][sample]={"role":roster.get(sample,{}).get("role"),"mapping":aggregate,"calls":calls,
                "depth":cov,"core":core,"final":final}
        if sample=="CongoA4B":
            record["selection"]=inspect(get("select_bonobo"))
            record["baseline13"]=phase(get("phase_baseline13"))
        if sample=="JOS3C1":
            item=inspect(get("assembly_genotypes"))
            item["paths"]=dataset(item,{"vcf":["assembly_genotypes_vcf"],"index":["assembly_genotypes_vcf_index","assembly_genotypes_index"]})
            record["assembly"]=item
        d=cov.get("autosomal_mean_depth")
        row=dict(sample=sample,role=record["role"],aggregate=aggregate["state"],calls=calls["state"],autosomal_mean_depth=d,
                 core=core["state"],final=final["state"],phased_sites=final.get("phased_sites"),phase_blocks=final.get("blocks"),
                 total_records=final.get("records"),phase_vcf=final["paths"].get("vcf"),phase_index=final["paths"].get("index"))
        table.writerow(row)
        md.append(f'| {sample} | {calls["state"]} | {f"{d:.2f}×" if d is not None else "–"} | {core["state"]} | {final["state"]} | {row["phased_sites"] if row["phased_sites"] is not None else "–"} | {row["phase_blocks"] if row["phase_blocks"] is not None else "–"} |')
        for stage,value in record.items():
            if isinstance(value,dict) and value["state"].endswith("error"):
                result["issues"].append({"sample":sample,"task":stage,"state":value["state"],"reason":value["reason"]})
    transmission = Counter()
    for name,t in tasks.items():
        if name.startswith("transmission_Chinobo_"):
            arm=inspect(t)
            transmission[arm["state"]+"_chromosomes"] += 1
            if arm["state"]=="complete":
                for field in ("phase_sites","phase_blocks"):
                    if field in arm:
                        transmission[field] += arm[field]
        if t["state"] in ("failed","blocked","held"):
            item=inspect(t)
            result["issues"].append(dict(sample=t["request"].get("sample"),task=name,state=item["state"],reason=item.get("reason",t.get("error"))))
        elif t["state"]=="complete" and t["request"].get("sample") and (name.startswith(("family_","hic_","transmission_","assembly_JOS3C1_","population_"))):
            aux=inspect(t)
            if aux["state"] in ("receipt error","held"):
                result["issues"].append(dict(sample=t["request"]["sample"],task=name,state=aux["state"],reason=aux.get("reason")))
    special=result["donors"]
    if "CongoA4B" in special:
        item=special["CongoA4B"]["selection"]
        md.extend(["",f"CongoA4B population selection is {item['state']}. Selected panel: {item.get('selected_model','pending')}."])
    if "Chinobo" in special and transmission:
        special["Chinobo"]["paternal_transmission"] = dict(transmission)
        msg=f"Chinobo paternal transmission has {transmission['complete_chromosomes']} completed chromosomes."
        if "phase_sites" in transmission:
            msg+=f" Those components contain {transmission['phase_sites']:,} sites in {transmission['phase_blocks']:,} phase blocks."
        md.extend(["",msg])
    if "JOS3C1" in special:
        item=special["JOS3C1"]["assembly"]
        md.extend(["",f"JOS3C1 standalone assembly VCF: {item['paths'].get('vcf',item['state'])}."])
    md.extend(["",f"Recorded holds and errors: {len(result['issues'])}. Details are in session_results.json.", "",
               "The TSV includes final VCF and CSI paths. The JSON includes original aggregate, call, core phase and final phase output paths."])
    publish(folder/"session_results.json",json.dumps(result,indent=2)+"\n")
    publish(folder/"session_results.tsv",tab.getvalue())
    publish(folder/"session_results.md","\n".join(md)+"\n")
    return folder/"session_results.md"
