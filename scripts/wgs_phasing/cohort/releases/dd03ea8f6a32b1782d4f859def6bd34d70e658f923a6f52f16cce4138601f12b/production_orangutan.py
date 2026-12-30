"""Standardize the qualified Josephine assembly and phase current compatible WGS calls."""
import argparse
from bisect import bisect_right
from collections import Counter
import fcntl
import gzip
import hashlib
from itertools import groupby
import json
from pathlib import Path
import sys

import pysam


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True)+"\n")
    tmp.replace(path)


def digest(path):
    with Path(path).open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest() if hasattr(hashlib, "file_digest") else chunk_hash(fh)


def chunk_hash(handle):
    h = hashlib.sha256()
    for b in iter(lambda: handle.read(1024 * 1024), b""):
        h.update(b)
    return h.hexdigest()


def stamp(path):
    path = Path(path)
    stat = path.stat()
    return {"path": str(path), "bytes": stat.st_size, "mtime_ns":stat.st_mtime_ns}


def index(path, preset):
    pysam.tabix_index(str(path), preset=preset, force=True, csi=True)


def source_paths(config):
    for candidate in [config["canonical"],config["legacy"]]:
        root = Path(candidate)
        if all((root / name).is_file() for name in config["products"]):
            return {name:root/name for name in config["products"]}
    raise FileNotFoundError("Missing qualified JOS3C1 products at "+config["canonical"]+" or "+config["legacy"])


class Mask:
    def __init__(self, records, *, phase=False):
        self.starts, self.ends, self.info = [], [], []
        for row in records:
            cols = row.split("\t")
            lo, hi = map(int, cols[1:3])
            require(0<=lo<hi and (not self.ends or self.ends[-1] <= lo), "Invalid assembly mask intervals")
            self.starts.append(lo)
            self.ends.append(hi)
            self.info.append((int(cols[3]),int(cols[4])) if phase else True)

    def get(self, start, end):
        i = bisect_right(self.starts, start)-1
        return self.info[i] if i>=0 and end<=self.ends[i] else None


def mask_rows(path, chrom):
    with pysam.TabixFile(str(path),index=str(path)+".csi") as tab:
        return list(tab.fetch(chrom)) if chrom in tab.contigs else []


def standardize(r, out, paths, config):
    for name, path in paths.items():
        mark = config["products"][name]
        require(path.stat().st_size==mark["bytes"], "Source size changed: "+name)
        if mark["sha256"]:
            require(digest(path)==mark["sha256"], "Source SHA256 changed: "+name)
        else:
            require(path.stat().st_mtime_ns==mark["mtime_ns"], "Source timestamp changed: "+name)
    bundle = read(paths["qualified_bundle.json"])
    chrom = r["chrom"]
    require((bundle["donor"],bundle["scope"],bundle["scientific_scope"],bundle["reference"]["assembly"]) ==
            ("JOS3C1","autosomes","genotype_and_local_phase",config["assembly"]), "Wrong assembly qualification")
    manifest = read(r["reference_manifest"])
    require(manifest["species"]=="orangutan" and list(manifest["autosomes"])==bundle["reference"]["autosomes"],
            "Native autosome dictionary differs from the qualified bundle")
    expected = bundle["by_contig"][chrom]
    with pysam.FastaFile(r["reference"]) as fasta:
        length = fasta.get_reference_length(chrom)
        require(length==manifest["lengths"][chrom]==expected["frame_test"]["length"],"Native chromosome length mismatch")
        checksum = hashlib.sha256()
        for start in range(0,length,1024*1024):
            checksum.update(fasta.fetch(chrom,start,min(length,start+1024*1024)).upper().encode())
        require(checksum.hexdigest()==expected["frame_test"]["native_sha256"],"Native FASTA sequence mismatch")

    masks = {}
    for name in ("genotype_callable.bed.gz","supported_phase.bed.gz"):
        rows = mask_rows(paths[name],chrom)
        masks[name] = Mask(rows,phase=name=="supported_phase.bed.gz")
        with pysam.BGZFile(str(out/name),"w") as fh:
            for line in rows:
                fh.write((line+"\n").encode())
        index(out/name,"bed")
    assembled = out/"assembly_genotypes.vcf.gz"
    anchors = Counter()
    count = 0
    with pysam.VariantFile(str(paths["qualified.vcf.gz"])) as src:
        require(list(src.header.samples)==["JOS3C1"],"Assembly donor header mismatch")
        header = src.header.copy()
        header.formats.add("PHS",1,"String","Assembly-local phase evidence")
        header.add_line("##assembly_evidence_bundle_sha256="+config["products"]["qualified_bundle.json"]["sha256"])
        with pysam.VariantFile(str(assembled),"wz",header=header) as dest:
            for record in src.fetch(chrom):
                start, end = record.start,record.start+len(record.ref)
                require(masks["genotype_callable.bed.gz"].get(start,end), "Assembly variant outside genotype-callable mask")
                record.translate(header)
                sample = record.samples["JOS3C1"]
                ps = sample.get("PS")
                if sample.phased and len(set(sample["GT"]))>1:
                    support = masks["supported_phase.bed.gz"].get(start,end)
                    require(support is not None and support[0]==ps,"Assembly phase set contradicts its qualified interval")
                    anchors[ps] += 1
                    sample["PHS"] = "ASSEMBLY"
                else:
                    require(ps is None,"Unexpected PS on an unphased assembly record")
                    sample["PHS"] = "UNPHASED"
                dest.write(record)
                count += 1
    index(assembled,"vcf")
    expect = expected["counts"]
    require(count==expect["qualified_variants"] and sum(anchors.values())==expect["phase_anchors"]
            and len(anchors)==expect["phase_blocks"],"Qualified record or phase counts differ")
    require(anchors==dict(masks["supported_phase.bed.gz"].info),"Per-block qualified anchor counts differ")
    outputs={"assembly_genotypes_vcf":str(assembled),"genotype_callable":str(out/"genotype_callable.bed.gz"),
             "supported_phase":str(out/"supported_phase.bed.gz")}
    return outputs,dict(records=count,phase_sites=sum(anchors.values()),phase_blocks=len(anchors))


def owned(artifact,r,chrom):
    require(artifact.get("status")=="complete","Upstream product is incomplete")
    for k in ("sample","version","reference"):
        require(artifact.get(k)==r[k],"Upstream owner mismatch: "+k)
    require(artifact.get("chrom",artifact.get("contig"))==chrom,"Upstream chromosome mismatch")
    if "reference_manifest_sha256" in artifact:
        require(digest(r["reference_manifest"])==artifact["reference_manifest_sha256"],"Upstream frame mismatch")


def project(r,out,aux):
    chrom = r["chrom"]
    shard, calls = read(r["source_shard"]),read(r["call_artifact"])
    for a in (shard,calls):
        owned(a,r,chrom)
    require(shard["operation"]=="standardize","Wrong assembly source kind")
    length = read(r["reference_manifest"])["lengths"][chrom]
    master = aux.shard(calls["outputs"]["vcf"],out/"caller.vcf",r["sample"],chrom,length)
    ref = aux.Reference(r["reference"],chrom)
    try:
        target = aux.target_index(master,chrom,ref)
    finally:
        ref.file.close()
    data = {}
    with pysam.VariantFile(shard["outputs"]["assembly_genotypes_vcf"]) as stream:
        for position,group in groupby(stream.fetch(chrom), key=lambda row:row.pos):
            records = list(group)
            if len(records)!=1:
                continue
            rec = records[0]
            cell = rec.samples[r["sample"]]
            if len(rec.alleles)!=2 or cell["PHS"]!="ASSEMBLY" or tuple(rec.filter)!=("PASS",):
                continue
            k=(rec.pos,rec.ref,rec.alts[0])
            if k in target[1] and cell.phased and set(cell["GT"])=={0,1}:
                data[k]=(str(cell["PS"]),cell["GT"][0],"ASSEMBLY")
    # Retain local source PS identifiers, including when an early source anchor
    # is absent from WGS. Suppress singleton projections with no supported link.
    size=Counter(block for block,_,_ in data.values())
    accepted={k:(int(block),bit,source) for k,(block,bit,source) in data.items() if size[block]>1}
    candidate=out/"assembly_component.vcf"
    aux.write_candidate(master,candidate,chrom,r["sample"],accepted,target[1])
    path=out/"assembly_component.vcf.gz"
    with candidate.open() as src, pysam.BGZFile(str(path),"w") as dest:
        for line in src:
            if line=="##WGS_phase_product=anchored_composite\n":
                line="##WGS_phase_product=assembly\n"
            dest.write(line.encode())
    index(path,"vcf")
    candidate.unlink()
    master.unlink()
    return {"vcf":str(path)},dict(records=target[4],phase_sites=len(accepted),
                                  phase_blocks=sum(n>1 for n in size.values()))


def gather(r,out):
    native = read(r["reference_manifest"])
    order = native["autosomes"]
    require(set(order)==set(r["shards"]),"Incomplete standalone assembly gather")
    totals = Counter()
    sources = []
    for chrom in order:
        shard = read(r["shards"][chrom])
        owned(shard,r,chrom)
        require(shard["operation"]=="standardize", "Unexpected assembly shard kind")
        sources.append(shard["outputs"])
        totals.update({k:shard[k] for k in ("records","phase_sites","phase_blocks")})
    outputs={}
    for key,name,preset in (("assembly_genotypes_vcf","assembly_genotypes.vcf.gz","vcf"),
                            ("genotype_callable","genotype_callable.bed.gz","bed"),
                            ("supported_phase","supported_phase.bed.gz","bed")):
        target = out/name
        with pysam.BGZFile(str(target),"w") as dest:
            for i,source in enumerate(sources):
                with gzip.open(source[key],"rb") as stream:
                    for row in stream:
                        if i==0 or not row.startswith(b"#"):
                            dest.write(row)
        index(target,preset)
        outputs[key]=str(target)
    summary=out/"assembly_genotypes.json"
    write(summary,dict(sample=r["sample"],assembly="GCA_028885655.2",scope="23 native autosomes",
                       counts=dict(totals),outputs=outputs,source_config=r["source_config"]))
    outputs["assembly_genotypes_manifest"]=str(summary)
    return outputs,dict(totals)


def files(r,config):
    required=[Path(r[k]) for k in ("source_config","reference","reference_manifest")]
    required.append(Path(r["reference"]+".fai"))
    if r["operation"]=="standardize":
        required.extend(source_paths(config).values())
    else:
        artifacts=[r["call_artifact"],r["source_shard"]] if r["operation"]=="assembly" else list(r["shards"].values())
        for artifact in artifacts:
            required.append(Path(artifact))
            obj=read(artifact)
            keys=("vcf",) if artifact==r.get("call_artifact") else ("assembly_genotypes_vcf","genotype_callable","supported_phase")
            for k in keys:
                path=Path(obj["outputs"][k])
                required.append(path)
                required.append(Path(str(path)+".csi") if Path(str(path)+".csi").is_file() else Path(str(path)+".tbi"))
    return [stamp(p) for p in sorted(set(required))]


def run(r,out,release):
    require((r["sample"],r["species"],r["sex"])==("JOS3C1","orangutan","female"),"Unexpected donor or sex")
    out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(Path(release).resolve()/"code"))
    import production_aux as aux
    config=read(r["source_config"])
    with (out/"worker.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        initial=files(r,config)
        binding=dict(inputs=initial,request=r,worker_sha256=digest(__file__),
                     helper_sha256={name:digest(Path(release)/"code"/name) for name in
                        ("production_aux.py","wgs_phasing/core/records.py")})
        receipt=out/"artifact.json"
        if receipt.is_file():
            old=read(receipt)
            require(old["binding"]==binding and all(stamp(i["path"])==i for i in old["files"]),"Completed assembly inputs or products changed")
            return old
        if r["operation"]=="standardize":
            outputs,counts=standardize(r,out,source_paths(config),config)
        elif r["operation"]=="assembly":
            outputs,counts=project(r,out,aux)
        elif r["operation"]=="gather":
            outputs,counts=gather(r,out)
        else:
            raise ValueError("Unknown assembly operation")
        for k,path in list(outputs.items()):
            if path.endswith(".gz"):
                outputs[k+"_index"]=path+".csi"
        require(all(stamp(i["path"])==i for i in initial),"Input changed during assembly processing")
        result={**{k:r[k] for k in ("sample","version","reference","reference_manifest","operation")},
                "request":r,"reference_manifest_sha256":digest(r["reference_manifest"]),"status":"complete",
                **counts,"outputs":outputs,"binding":binding,"files":[stamp(p) for p in outputs.values()]}
        if "chrom" in r:
            result["chrom"]=r["chrom"]
        if r["operation"]=="assembly":
            result.update(role="ASSEMBLY",state="ready" if counts["phase_sites"] else "held",vcf=outputs["vcf"])
        write(receipt,result)
        return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("request","out","release"):
        p.add_argument("--"+arg,required=True)
    args=p.parse_args()
    run(read(args.request),args.out,args.release)
