"""Tabulate observations and draw the matched assembly and phase continuity report."""
import csv
import math
from pathlib import Path
from statistics import median
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from holdout import EXPECTED_EDGES, RESERVED

INK, BLUE, GREY, PALE = "#2B2D42", "#2E86AB", "#596077", "#E0E0E0"
LIGHT = "#F2F6F8"
ACCENT = "#C73E1D"
W,H=1008,648
TAGS={
 "distance": ["1-100","101-1000","1001-10000","10001-100000",">100000"],
 "variant": ["SNP","MNV","INDEL_OR_COMPLEX"],
 "context": ["NONE","SIMPLE_REPEAT","CONSENSUS_SV","CONSENSUS_SV,SIMPLE_REPEAT"],
 "depth": ["<10","10-19","20-39","40-79","80+","unknown"]}
LABELS={"SNP":"SNV","MNV":"MNV","INDEL_OR_COMPLEX":"Indel / complex","NONE":"Neither tag",
        "SIMPLE_REPEAT":"Simple repeat","CONSENSUS_SV":"SV","CONSENSUS_SV,SIMPLE_REPEAT":"SV and repeat",
        "101-1000":"101 to 1,000","1001-10000":"1,001 to 10,000","10001-100000":"10,001 to 100,000",
        ">100000":">100,000","1-100":"1 to 100","unknown":"Unknown"}
DESC={"distance":"Separation (bp)","variant":"Variant class","context":"Endpoint context","depth":"Lower depth (×)"}
PHASE_KEYS=("fixed supported discordant control_supported control_discordant shared "
            "final_shared_discordant control_shared_discordant both_discordant "
            "reads_supported reads_discordant reads_shared reads_shared_discordant reads_both_discordant "
            "final_on_reads_shared_discordant").split()
TAGS["interval_context"]=TAGS["context"]
DESC["interval_context"]="Interval context"
COMP=("H20961","C8861")

def pct(n,d):
    return n*100/d if d else None

def num(n):
    return f"{n:,}" if n is not None else "NA"

def fmt(x,d=2,sign=False):
    if x is None: return "NA"
    if sign and x!=0 and abs(x)<.5*10**(-d): return f"{x:+.1e}"
    return f"{x:+.{d}f}" if sign else f"{x:.{d}f}"

def tsv(path,rows):
    if not rows: return
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w",newline="") as stream:
        out=csv.DictWriter(stream,fieldnames=keys,delimiter="\t",lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k:("NA" if v is None else v) for k,v in row.items()})

def combine(group,kind="phase",tag=None):
    def get(c,key):
        if key=="phase":
            return c[kind].get(tag,{}) if tag is not None else c[kind]
        if tag is not None:
            if kind not in ("depth","variant","context"): return {}
            return c.get(key+"_strata",{}).get(kind,{}).get(tag,{})
        return c.get(key,{})
    r={key:sum(get(c,"phase").get(key,0) for c in group) for key in PHASE_KEYS}
    core=any("core_supported" in c["phase"] for c in group)
    for key in ("core_supported","core_discordant","core_shared","core_shared_discordant","final_on_core_shared_discordant","core_both_discordant"):
        r[key]=sum(get(c,"phase").get(key,0) for c in group) if core else None
    r["core_support_pct"]=pct(r["core_supported"],r["fixed"]) if core else None
    r["core_discordant_pct"]=pct(r["core_discordant"],r["core_supported"])
    r["core_shared_pct_discordant"]=pct(r["core_shared_discordant"],r["core_shared"])
    r["final_on_core_shared_pct_discordant"]=pct(r["final_on_core_shared_discordant"],r["core_shared"])
    r["delta_error_vs_core_pp"]=pct(r["final_on_core_shared_discordant"]-r["core_shared_discordant"],r["core_shared"]) if core else None
    for key in ("genotype","control_genotype"):
        for v in ("assessed","discordant"):
            r[key+"_"+v]=sum(get(c,key).get(v,0) for c in group) if tag is None or (kind in ("depth","variant","context")) else None
        r[key+"_discordant_pct"]=pct(r[key+"_discordant"],r[key+"_assessed"])
    for prefix in ("","control_","reads_"):
        r[prefix+"support_pct"]=pct(r[prefix+"supported"],r["fixed"])
        r[prefix+"discordant_pct"]=pct(r[prefix+"discordant"],r[prefix+"supported"])
    for prefix in ("final_","control_","reads_","final_on_reads_"):
        denom="reads_shared" if "reads" in prefix else "shared"
        r[prefix+"shared_pct_discordant"]=pct(r[prefix+"shared_discordant"],r[denom])
    r["final_only_discordant_on_shared"]=r["final_shared_discordant"]-r["both_discordant"]
    r["control_only_discordant_on_shared"]=r["control_shared_discordant"]-r["both_discordant"]
    r["delta_error_pp"]=pct(r["final_shared_discordant"]-r["control_shared_discordant"],r["shared"])
    r["delta_support_pp"]=pct(r["supported"]-r["control_supported"],r["fixed"])
    r["delta_error_vs_reads_pp"]=pct(r["final_on_reads_shared_discordant"]-r["reads_shared_discordant"],r["reads_shared"])
    for prefix in ("control","reads","core"):
        before=prefix+"_"
        only_final="final_only_vs_"+before
        only_other=prefix+"_only_vs_final_"
        shared="shared" if prefix=="control" else before+"shared"
        final_discord_key="final_shared_discordant" if prefix=="control" else "final_on_"+shared+"_discordant"
        for k in ("supported","discordant","discordant_pct"):
            r[only_final+k]=r[only_other+k]=None
        if r[shared] is None: continue
        r[only_final+"supported"]=r["supported"]-r[shared]
        r[only_final+"discordant"]=r["discordant"]-r[final_discord_key]
        r[only_other+"supported"]=r[before+"supported"]-r[shared]
        r[only_other+"discordant"]=r[before+"discordant"]-r[before+"shared_discordant"]
        for k in [only_final,only_other]:
            r[k+"discordant_pct"]=pct(r[k+"discordant"],r[k+"supported"])
    return r

def summary_row(items,donor,split,chrom=""):
    group=[c for c in items if c["donor"]==donor and (split=="all" or c["split"]==split) and (not chrom or c["chrom"]==chrom)]
    expected=[c for c in EXPECTED_EDGES[donor] if (split=="all" or (c in RESERVED[donor])==(split=="reserved")) and (not chrom or chrom==c)]
    r=dict(donor=donor,split=split,chrom=chrom,observed_chromosomes=len(group),expected_chromosomes=len(expected),
           expected_fixed=sum(EXPECTED_EDGES[donor][c] for c in expected),**combine(group))
    if group and all('comparator' in c for c in group):
        for key in ('autosomal_bp','genotype_bp','phase_bp','phase_anchors','phase_blocks','phase_pairs'):
            r['assembly_'+key]=sum(c['comparator']['inventory'][key] for c in group)
        for key in ('selected_span_bp','selected_blocks'):
            r[key]=sum(c['comparator'][key] for c in group)
        for key in ('assembly_genotype_bp','assembly_phase_bp','selected_span_bp'):
            r[key+'_pct']=pct(r[key],r['assembly_autosomal_bp'])
    omitted=[]
    if len(group)>1:
        for c in group:
            p=c["phase"]
            d=pct(r["final_shared_discordant"]-r["control_shared_discordant"]-p["final_shared_discordant"]+p["control_shared_discordant"],r["shared"]-p["shared"])
            if d is not None: omitted.append(d)
    r["drop_one_min_delta_pp"]=min(omitted,default=None)
    r["drop_one_max_delta_pp"]=max(omitted,default=None)
    if not group:
        for k in combine([]): r[k]=None
    return r,group

def collect(items):
    observed=set()
    for c in items:
        d,a=c["donor"],c["chrom"]
        if (d,a) in observed or c["phase"]["fixed"]!=EXPECTED_EDGES[d][a]:
            raise ValueError("Duplicate result or wrong assessment denominator for "+d+" "+a)
        if c["split"]!=("reserved" if a in RESERVED[d] else "development"):
            raise ValueError("Incorrect chromosome split for "+d+" "+a)
        observed.add((d,a))
        for kind in TAGS:
            if sum(v.get("fixed",0) for v in c[kind].values())!=c["phase"]["fixed"]:
                raise ValueError("Non-exhaustive "+kind+" in "+d+" "+a)
    rows,chroms,strata=[],[],[]
    for d in COMP:
        for split in ("reserved","development","all"):
            row,group=summary_row(items,d,split)
            rows.append(row)
            if not group: continue
            if all("source" in c for c in group):
                for tag in sorted({t for c in group for t in c["source"]}):
                    strata.append(dict(donor=d,split=split,dimension="source",category=tag,**combine(group,"source",tag)))
            strata.append(dict(donor=d,split=split,dimension="block_set",category="all_qualified",**combine(group,"all_phase")))
            for k,tags in TAGS.items():
                extra=sorted(set(t for c in group for t in c[k])-set(tags))
                for tag in tags+extra:
                    strata.append(dict(donor=d,split=split,dimension=k,category=tag,**combine(group,k,tag)))
        for a in EXPECTED_EDGES[d]:
            split="reserved" if a in RESERVED[d] else "development"
            chroms.append(summary_row(items,d,split,a)[0])
    return rows,chroms,strata

def continuity_tables(scans,donors):
    by={c["donor"]:c for c in scans}
    if len(by)!=len(scans): raise ValueError("Duplicate donor scan")
    tables,curves=[],[]
    for row in donors:
        d=row["donor"]
        if d not in by: continue
        c=by[d]
        for chrom,a in [("total",c["total"])]+list(c["contigs"].items()):
            pre=dict(donor=d,species=row["species"],chrom=chrom,verified=c["verified"])
            metrics={k:v for k,v in a.items() if not isinstance(v,(list,dict))}
            tables.append(dict(**pre,autosomal_depth_x=row["mean_autosomal_depth_x"],autosomal_fraction_20x=row["fraction_at_least_20"],
                               **metrics,phased_pct=pct(a["phased"],a["eligible"]),**{"snv_"+k:v for k,v in a["snv_qc"].items()},
                               **{"source_"+k:v for k,v in a["sources"].items()}))
            for b in a["distance"]: curves.append(dict(**pre,**b))
    return by,tables,curves

# All positions in points measured from the top left. Captions occupy their own band.
def txt(f,x,y,s,size=10,strong=False,col=INK,align="left"):
    return f.text(x/W,1-y/H,str(s),ha=align,va="center",fontsize=size,fontweight="bold" if strong else "normal",color=col)

def line(f,x,y,X,Y,color=PALE,width=.7):
    f.add_artist(Line2D([x/W,X/W],[1-y/H,1-Y/H],transform=f.transFigure,color=color,lw=width,zorder=0,solid_capstyle="butt"))

def mark(f,x,y,baseline=False):
    f.add_artist(Line2D([x/W],[1-y/H],transform=f.transFigure,marker="s" if baseline else "o",ls="",
                        markersize=4.4 if baseline else 5.3,markeredgewidth=1,markeredgecolor=GREY if baseline else BLUE,
                        markerfacecolor="white" if baseline else BLUE,zorder=2))

def page(n,title,sub,status):
    f=plt.figure(figsize=(W/72,H/72),facecolor="white")
    txt(f,40,25,"TETRAPLOID PROJECT    /    FINAL DONOR PHASING",9,True,BLUE)
    txt(f,968,25,status+"     /     "+str(n).zfill(2),9,True,ACCENT if "PARTIAL" in status else GREY,"right")
    txt(f,40,55,title,20,True)
    txt(f,40,81,sub,11,False,GREY)
    line(f,40,100,968,100)
    return f

def caption(f,notes):
    line(f,40,558,968,558)
    for j,s in enumerate(notes): txt(f,40,575+16*j,s,9.4,False,GREY)

def scale(f,x,w,y,top):
    line(f,x,y,x+w,y,GREY)
    for z in (0,.5,1):
        line(f,x+w*z,y,x+w*z,y+3,GREY)
        txt(f,x+w*z,y-7,f"{top*z:g}",8,False,GREY,"center")

def pairs(f,rows,y,step,mode):
    # Position determines percent. Upper circles = final, lower squares = prior candidate.
    values=[r[k] for _,r in rows for k in ("final_shared_pct_discordant","control_shared_pct_discordant") if r and r[k]!=None]
    ceiling=max(values,default=0)
    limits=[.1,.2,.5,1,2,3,4,5,6,8,10,15,20,25,30,40,50,60,80,100]
    top=next((p for p in limits if p>=ceiling),100)
    mark(f,44,y-55)
    txt(f,55,y-55,"Final pooled VCF",9,True)
    mark(f,175,y-55,True)
    txt(f,186,y-55,"Archived decisions" if mode=="historical" else "Archived VCF",9,True)
    txt(f,385,y-55,"Supported / fixed (%)",10,True,INK,"center")
    txt(f,752,y-55,"Discordant / shared (%)",10,True,INK,"center")
    scale(f,295,138,y-20,100)
    scale(f,657,166,y-20,top)
    for x,s in [(263,"Fixed"),(502,"Final"),(557,"Earlier"),(632,"Shared"),(895,"Final"),(967,"Earlier")]:
        txt(f,x,y-27,s,9,True,GREY,"right")
    for j,(label,r) in enumerate(rows):
        Y=y+step*j
        if r is None:
            line(f,40,Y-step*.48,968,Y-step*.48)
            txt(f,40,Y,label,9.6,True,BLUE)
            continue
        txt(f,40,Y,label,9.4,True if "*" in label or "Reserved" in label else False)
        if not r.get("observed_chromosomes",1):
            txt(f,263,Y,"Missing",9,False,ACCENT,"right")
            continue
        for x,k in [(263,"fixed"),(632,"shared")]:
            txt(f,x,Y,num(r[k]),9.2,False,INK,"right")
        for i,(ky,ke) in enumerate([("support_pct","final_shared_pct_discordant"),("control_support_pct","control_shared_pct_discordant")]):
            for k,x,w,m,tx,precision in ((ky,295,138,100,502+55*i,2),(ke,657,166,top,895+72*i,3)):
                if r[k]!=None: mark(f,x+w*r[k]/m,Y+(-3 if i==0 else 3),i==1)
                txt(f,tx,Y,fmt(r[k],precision),9.2,i==0,INK if not i else GREY,"right")
        if (mode=="summary" and j==2) or (mode=="historical" and j==6): line(f,40,Y+step*.5,968,Y+step*.5)

def first(f,rows):
    lab={"reserved":"Reserved","development":"Development","all":"All"}
    pairs(f,[(f"{r['donor']}   {lab[r['split']]}   {r['observed_chromosomes']}/{r['expected_chromosomes']}",r) for r in rows],178,23,"summary")
    line(f,40,315,968,315)
    txt(f,40,334,"What changed on the six previously reserved autosomes per donor?",12,True)
    for j,r in enumerate([r for r in rows if r["split"]=="reserved"]):
        x=40+j*478
        txt(f,x,362,r["donor"]+"   /   "+str(r["observed_chromosomes"])+" of 6 available",10,True,BLUE)
        if not r["observed_chromosomes"]: 
            txt(f,x,385,"No reserved chromosome results available.",10)
            continue
        gain=r["supported"]-r["control_supported"]
        dev=r["delta_error_pp"]
        txt(f,x,385,f"{gain:+,} supported pairs    /    {fmt(dev,3,True)} pp discordance",11,True)
        txt(f,x,405,f"Only the final file disagrees on {num(r['final_only_discordant_on_shared'])} shared pairs.",9.4)
        txt(f,x,421,f"Only the earlier file disagrees on {num(r['control_only_discordant_on_shared'])} pairs. Both disagree on {num(r['both_discordant'])}.",9.4)
        txt(f,x,442,f"Omitting one chromosome gives {fmt(r['drop_one_min_delta_pp'],3,True)} to {fmt(r['drop_one_max_delta_pp'],3,True)} pp.",9.4,False,GREY)
        txt(f,x,466,"Comparison with pooled reads alone",10,True)
        txt(f,x,484,f"Final {fmt(r['final_on_reads_shared_pct_discordant'],3)}% vs reads {fmt(r['reads_shared_pct_discordant'],3)}% discordant on {num(r['reads_shared'])} shared pairs.",9.4)
        txt(f,x,508,"Genotype disagreement inside the callable mask",10,True)
        txt(f,x,526,f"Final {num(r['genotype_discordant'])} / {num(r['genotype_assessed'])} assessed calls ({fmt(r['genotype_discordant_pct'],3)}%).",9.4)
    caption(f,["Fixed pairs are adjacent heterozygotes in qualified local assembly blocks. Support requires matching both endpoints and linking them in one phase set.",
               "More support means broader coverage. Lower discordance means better relative phase agreement on the same pairs. Changes are final minus earlier in percentage points (pp).",
               "The earlier VCF predates pooling, so differences can reflect several changes. Reads alone use the current WGS pool. Genotypes have a separate record denominator.",
               "The reserved chromosomes were assessed during development. These comparisons are repeat checks. Omission ranges describe sensitivity to individual chromosomes.",
               "Each assembly measures one donor locally. A whole block can reverse labels without changing this score. NA indicates no denominator or unavailable evidence."])

def qc(f,roster,by):
    labels=[(40,"Donor"),(163,"Depth"),(224,"≥20×"),(295,"Phased"),(361,"N50"),(426,"Sites"),(492,"Alt"),(672,"≤100 bp"),(766,"1 to 5 kb"),(862,"50 to 100 kb"),(962,"1 to 5 Mb")]
    for x,label in labels:
        txt(f,x,128,label,10,True,INK,"left" if x==40 else "right")
    for (x,_),unit in zip(labels[1:],["mean ×","% bases","% eligible","kb","/ block","median","% pairs","% pairs","% pairs","% pairs"]):
        txt(f,x,144,unit,8.5,False,GREY,"right")
    txt(f,552,128,"Same PS",9.3,True,INK,"center")
    txt(f,552,144,"0 to 100%",8,False,GREY,"center")
    line(f,40,157,968,157)
    for j,row in enumerate(roster):
        y=172+j*27
        d=row["donor"]
        txt(f,40,y,d,10,True)
        txt(f,163,y,fmt(float(row["mean_autosomal_depth_x"]),1),10,False,INK,"right")
        txt(f,224,y,fmt(100*float(row["fraction_at_least_20"]),2),10,False,INK,"right")
        if d not in by:
            txt(f,260,y,"VCF scan missing",9,False,ACCENT)
            continue
        scan=by[d]
        if not scan["verified"]: txt(f,100,y,"!",9,True,ACCENT)
        a=scan["total"]
        p=pct(a["phased"],a["eligible"])
        for x,val in [(295,fmt(p)),(361,fmt(a["span_n50_bp"]/1000 if a["span_n50_bp"] else None,1)),
                      (426,fmt(a["phased"]/a["blocks"] if a["blocks"] else None,1)),(492,fmt(a["snv_qc"]["median_alt_fraction"],3))]:
            txt(f,x,y,val,10,False,INK,"right")
        bands=a["distance"]
        for i,x in zip([0,3,6,9],[672,766,862,962]):
            b=bands[i]
            txt(f,x,y,fmt(pct(b["same_ps"],b["pairs"])),10,i==3,INK,"right")
        line(f,513,y+9,591,y+9,PALE)
        ys=[y+9-b["fraction"]*18 if b["fraction"]!=None else math.nan for b in bands]
        f.add_artist(Line2D([(513+i*78/9)/W for i in range(10)],[1-v/H for v in ys],transform=f.transFigure,marker="o",ms=2.2,lw=1.1,color=BLUE))
        if j<len(roster)-1 and row["species"]!=roster[j+1]["species"]: line(f,40,y+13,968,y+13)
    caption(f,["Depth and breadth at ≥20× are autosomal. Other columns cover all selected nuclear contigs. N50 weights each phase set by the inclusive span from first to last phased site.",
               "Sites per block is the mean phased site count. Alt is the median ALT / (REF + ALT reads) for eligible SNVs with usable allele depths. It conditions on sites already called.",
               "Each blue profile gives the fraction of eligible pairs in one phase set (PS) across ten increasing distance bands, from 1 to 100 bp through >1 to 5 Mb.",
               "The four columns give exact percentages for selected bands. Left endpoints are excluded, right endpoints included. Unphased endpoints remain in the denominator.",
               "Higher linkage means longer usable connections. It cannot establish correct allele orientation. NA means no observations. An exclamation mark flags unverified input."])


def opening(f,rows):
    for j,r in enumerate([a for a in rows if a["split"]=="reserved"]):
        x=40+480*j
        txt(f,x,128,r["donor"]+"    /    "+("Human" if j==0 else "Chimpanzee"),14,True)
        txt(f,x+440,128,str(r["observed_chromosomes"])+" of 6 autosomes",10,True,GREY,"right")
        if not r["observed_chromosomes"]:
            txt(f,x,167,"No reserved chromosome results available.",11,False,ACCENT)
            continue
        value=pct(r["supported"]-r["discordant"],r["supported"])
        txt(f,x,171,(fmt(value,3)+"%" if value is not None else "NA"),24,True,BLUE)
        txt(f,x+147,163,"agreement among linked pairs",12,True)
        txt(f,x+147,182,num(r["discordant"])+" disagreements in "+num(r["supported"])+" linked pairs",10)
        txt(f,x,216,"What fraction of the assembly pairs can we test?",11,True)
        line(f,x,242,x+440,242,PALE,16)
        if r["supported"]:
            line(f,x,242,x+440*r["supported"]/r["fixed"],242,BLUE,16)
        txt(f,x,268,f'{num(r["supported"])} of {num(r["fixed"])} pairs linked ({fmt(r["support_pct"])}%)',10,True)
        txt(f,x,285,num(r["fixed"]-r["supported"])+" pairs lack a matching genotype or phase link.",10)
        if "selected_span_bp_pct" in r:
            txt(f,x,301,f"Assembly masks cover {fmt(r['assembly_genotype_bp_pct'],1)}% of bases for GT and {fmt(r['selected_span_bp_pct'],1)}% for the phase test.",9.6,False,GREY)
        txt(f,x,323,"How does the final file compare on identical pairs?",11,True)
        for off,header in [(0,"Comparison"),(191,"Shared"),(280,"Final discord."),(367,"Other discord."),(440,"Δ pp")]:
            txt(f,x+off,345,header,9,True,GREY,"left" if not off else "right")
        line(f,x,354,x+440,354)
        tests=[("Before pooling","shared","final_shared_pct_discordant","control_shared_pct_discordant","delta_error_pp"),
               ("Reads alone","reads_shared","final_on_reads_shared_pct_discordant","reads_shared_pct_discordant","delta_error_vs_reads_pp")]
        if r["core_supported"] is not None:
            tests.append(("Before family","core_shared","final_on_core_shared_pct_discordant","core_shared_pct_discordant","delta_error_vs_core_pp"))
        for t,(name,key,m,n,delta) in enumerate(tests):
            y=370+23*t
            txt(f,x,y,name,10)
            txt(f,x+191,y,num(r[key]),10,False,INK,"right")
            for off,k in [(280,m),(367,n)]:
                txt(f,x+off,y,fmt(r[k],3)+("%" if r[k] is not None else ""),10,k==m,INK,"right")
            txt(f,x+440,y,fmt(r[delta],3,True),10,True,INK,"right")
        line(f,x,435,x+440,435)
        if r["shared"]:
            a=r["final_shared_discordant"]-r["control_shared_discordant"]
            v="fewer" if a<0 else "more"
            b=r["supported"]-r["control_supported"]
            w="fewer" if b<0 else "more"
            txt(f,x,460,"Relative to the file before pooling",10.5,True)
            txt(f,x,482,(f"The final file disagrees on {num(abs(a))} {v} shared pairs." if a else "The two files have equal disagreement counts on shared pairs."),10.2)
            txt(f,x,501,(f"It links {num(abs(b))} {w} pairs across the fixed assembly set." if b else "Both files link equal numbers of fixed assembly pairs."),10.2)
            added=r["final_only_vs_control_supported"]
            extra=r["final_only_vs_control_discordant"]
            if added: txt(f,x,520,f"Of {num(added)} pairs linked only in the final file, {num(extra)} disagree ({fmt(pct(extra,added),3)}%).",10.2)
        else: txt(f,x,470,"No pairs were shared with the earlier file.",10.5,True)
    caption(f,["Top, higher agreement is better. Each test uses neighboring heterozygotes in a qualified phase block of the same donor’s assembly. Blue bars show coverage of those pairs.",
               "Below, percentages show disagreements on pairs linked in both files in that row. Lower is better. A negative change (Δ pp) means fewer disagreements in the final file.",
               "Before pooling uses the archived benchmark. Reads alone uses current WGS. Before family uses C8861’s pooled core. These checks cannot isolate the effect of extra depth.",
               "A local match means the same relative allele order at the two sites. It cannot establish chromosome-wide accuracy, global haplotype labels or correctness for other donors.",
               "The original reserved chromosomes are being checked again. These data were already examined in calibration. NA indicates no denominator."])
    
def genotype_page(f,rows,strata):
    # Each column displays one donor's final genotypes on the respective callable regions.
    deck=[]
    for dim in ["all","variant","depth","context"]:
        if dim=="all":
            deck.append(("Chromosomes",None))
            for s in ("reserved","development","all"):
                deck.append((s.capitalize(),[next(r for r in rows if r["split"]==s and r["donor"]==d) for d in COMP]))
        else:
            deck.append((dict(variant="Variant class",context="Site context",depth="Site depth (×)")[dim],None))
            for t in TAGS[dim]:
                deck.append((LABELS.get(t,t),[next((r for r in strata if r["donor"]==d and r["split"]=="all" and r["dimension"]==dim and r["category"]==t),{}) for d in COMP]))
    top=max((r.get("genotype_discordant_pct") or 0 for _,vals in deck if vals for r in vals),default=0)
    maximum=next((v for v in (1,2,5,10,20,30,40,50,60,80,100) if v>=top),100)
    for i,d in enumerate(COMP):
        x=203+397*i
        txt(f,x,119,d,11,True,BLUE)
        txt(f,x+72,145,"Assessed",9,True,GREY,"right")
        txt(f,x+153,145,"Disagree",9,True,GREY,"right")
        txt(f,x+360,145,"%",9,True,GREY,"right")
        scale(f,x+182,118,150,maximum)
    for j,(label,linevals) in enumerate(deck):
        y=169+18.8*j
        if linevals is None:
            line(f,40,y-8,968,y-8)
            txt(f,40,y,label,9.6,True,BLUE)
            continue
        txt(f,40,y,label,9.4)
        for i,r in enumerate(linevals):
            x=203+397*i
            if not r.get("observed_chromosomes",1): r={}
            v=r.get("genotype_discordant_pct")
            txt(f,x+72,y,num(r.get("genotype_assessed")),9.5,False,INK,"right")
            txt(f,x+153,y,num(r.get("genotype_discordant")),9.5,False,INK,"right")
            if v!=None:
                line(f,x+182,y,x+300,y,PALE,.7)
                mark(f,x+182+118*v/maximum,y)
            txt(f,x+360,y,fmt(v,3),9.5,True,INK,"right")
    caption(f,["Each percentage counts discordant calls divided by assessed calls. Blue dots show percentages on a common scale. Smaller values indicate closer genotype agreement.",
               "Variant, depth and context rows pool all available autosomes within each donor. Each section partitions assessed records. NA indicates missing results or no denominator.",
               "An SV tag indicates overlap with a consensus structural variant. The simple repeat and SV categories are mutually exclusive except in the combined row.",
               "This check concerns the alleles called at individual sites. It uses the genotype mask independently of assembly phase blocks. Missed variants require a separate recall test.",
               "The two assemblies cover different sequence. Compare strata within each donor and use the counts to identify small denominators."])


def historical_tables(comparisons):
    hs=[]
    for c in comparisons:
        if c.get("historical_phase") is None: continue
        hs.append(dict(donor=c["donor"],chrom=c["chrom"],split=c["split"],phase=c["historical_phase"]))
    table=[]
    for d in COMP:
        for chrom in [*RESERVED[d],""]:
            row,_=summary_row(hs,d,"reserved",chrom)
            row["archived_test"]="tested_core_r09" if d=="H20961" else "corrected/western_kevin"
            for k in list(row):
                if "genotype" in k or "reads" in k or "core" in k: del row[k]
            table.append(row)
    return table

def linkage(f,donors,scans):
    groups=[("Human",{"human"},[("H20961",BLUE,"o"),("Low depth","#6C5B7B","s")]),
            ("Chimpanzee",{"chimp"},[("C8861",BLUE,"o"),("C40280","#6C5B7B","s")]),
            ("Other donors",{"bonobo","chinobo","orangutan"},[("Chinobo","#CC79A7","^"),("CongoA4B","#009E73","o"),("JOS3C1","#CBA808","s")])]
    cuts=["0.1","0.5","1","5","10","50","100","500","1M","5M"]
    for i,(name,species,marks) in enumerate(groups):
        x=64+318*i
        rows=[a for a in donors if a["species"] in species]
        selected=[a for a in rows if a["donor"] in scans]
        txt(f,x,126,f"{name}   /   {len(selected)} of {len(rows)}",12,True)
        ax=f.add_axes((x/W,230/H,258/W,235/H))
        ax.set_xlim(-.23,9.23)
        ax.set_ylim(-2,102)
        ax.set_xticks(range(10))
        ax.set_xticklabels(cuts)
        ax.set_yticks([0,25,50,75,100])
        ax.tick_params(length=2,colors=GREY,labelsize=8.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        for side in ["left","bottom"]:
            ax.spines[side].set_color(GREY)
            ax.spines[side].set_linewidth(.65)
        ax.grid(axis="y",color=PALE,linewidth=.5)
        ax.set_xlabel("Upper limit (kb, M denotes Mb)",fontsize=9.5,labelpad=6)
        if i==0: ax.set_ylabel("Eligible pairs linked (%)",fontsize=10)
        styles={lab:(c,shape) for lab,c,shape in marks}
        if i<2: marks=marks+[("Others","#A2A7B3",".")]
        for j,(lab,c,shape) in enumerate(marks):
            p=x+sum(len(label)*5.8+22 for label,_,_ in marks[:j])
            f.add_artist(Line2D([p/W],[1-150/H],transform=f.transFigure,marker=shape,color=c,ms=6))
            txt(f,p+9,150,lab,8.8)
        rates=[]
        for a in selected:
            d=a["donor"]
            lab="Low depth" if d in ("H1","H9","KOLF") else d
            color,shape=styles.get(lab,("#A2A7B3","."))
            curve=[pct(b["same_ps"],b["pairs"]) for b in scans[d]["total"]["distance"]]
            rates.append(curve)
            prominent=lab in styles
            ax.plot(range(10),[v if v is not None else math.nan for v in curve],lw=1.55 if prominent else .9,
                    ms=4.3 if prominent else 3,color=color,marker=shape,zorder=4 if prominent else 2,alpha=.92 if prominent else .66)
        if not rates:
            txt(f,x,492,"No donor scans available.",10,False,ACCENT)
            continue
        txt(f,x,483,"Median across available donors",10,True)
        for j,(b,label) in enumerate([(0,"Up to 100 bp"),(3,"Over 1 to 5 kb"),(6,"Over 50 to 100 kb")]):
            vals=[r[b] for r in rates if r[b] is not None]
            txt(f,x,503+17*j,label,9.6)
            txt(f,x+254,503+17*j,(fmt(median(vals))+"%" if vals else "NA"),9.6,True,INK,"right")
    caption(f,["Each line follows one donor across separate distance bands. Positions on the horizontal axis are ordered categories. The first eight limits use kb. The last two are 1 and 5 Mb.",
               "The numerator includes linked pairs with the same phase set on the same contig. All eligible pairs in the band count toward the denominator. A missing band has no point.",
               "Highlighting identifies H20961 and C8861, the three shallow human inputs (H1, H9 and KOLF) and C40280, the chimpanzee with the lowest site yield. Other lines are gray.",
               "Each donor contributes once to the median for any band with eligible pairs. The last panel combines three distinct biological backgrounds for display.",
               "Long links may be useful for markers far apart. Local assembly checks cannot test those long links directly. See the next pages for exact donor values."])

def run(comparisons,continuities,donors,output_dir):
    out=Path(output_dir)
    out.mkdir(parents=True,exist_ok=True)
    rows,chroms,strata=collect(comparisons)
    scans,tables,curves=continuity_tables(continuities,donors)
    historical=historical_tables(comparisons)
    tsv(out/"assembly_summary.tsv",rows)
    tsv(out/"archived_selection.tsv",historical)
    tsv(out/"pair_status.tsv",[dict(donor=c["donor"],chrom=c["chrom"],split=c["split"],product=k,**{tag:a.get(tag,0) for tag in ("missing_matching_genotype","no_explicit_phase","different_phase_run","linked")}) for c in comparisons for k,a in c.get("pair_status",{}).items()])
    tsv(out/"assembly_chromosomes.tsv",chroms)
    tsv(out/"assembly_strata.tsv",strata)
    tsv(out/"phase_continuity.tsv",tables)
    tsv(out/"linkage_by_distance.tsv",curves)
    status=f"{len(comparisons)}/45 AUTOSOMES     {len(scans)}/28 DONOR SCANS"
    if len(comparisons)!=45 or len(scans)!=28: status="PARTIAL    /    "+status
    with (out/"How_to_read.txt").open("w") as fh:
        fh.write("Scope: "+status+"\n")
        fh.write("The primary comparisons use reserved autosomes. The split was fixed during the original study, so this is a repeat comparison. "
                 "Support is the number of assembly pairs linked by one VCF. Discordance counts changes of orientation. "
                 "For each control, shared pairs are those linked in both products. Higher support and lower discordance are favorable. "
                 "Whole-block reversals cannot be detected. Long-distance continuity is descriptive. It cannot prove correct phase.\n\n")
        fh.write("assembly_summary.tsv combines integer counts by donor and split. The all row includes development and reserved autosomes. "
                 "Zero observations produce NA. Unavailable chromosomes are omitted from pooled results, with observed and expected counts shown separately. "
                 "assembly_chromosomes.tsv reports one row per autosome. The percentage-point deltas subtract the comparator from the final product. "
                 "The drop_one range recalculates the paired difference on all but one chromosome in turn. It is a sensitivity check.\n")
        fh.write("Assembly coverage uses total reference bases on the included autosomes. assembly_genotype_bp is the genotype-callable mask. "
                 "assembly_phase_bp is the full supported phase mask. selected_span_bp sums only assessment block spans, including the sequence between their anchors. "
                 "A base inside a block need not be a heterozygous site or directly tested. The Phase comparison still counts adjacent anchor pairs. GT denotes genotype.\\n")
        fh.write("control refers to the r12 retained_native_baseline VCF from before pooling. reads uses the same WGS pool as the final file and reads alone. "
                 "core refers to the pooled C8861 core. shared and both_discordant without a prefix refer to the control comparison. "
                 "final_shared_discordant counts final disagreements on shared pairs. final_only_discordant_on_shared removes disagreements also found in the control. "
                 "final_only_vs_control counts the pairs that the control did not link. The suffix _pct denotes percentages and _pp denotes percentage points.\n")
        fh.write("archived_selection.tsv is separate. Its control columns use original reserved assessment tables for the selected models. "
                 "H20961 uses tested_core_r09. C8861 uses corrected/western_kevin. NA means unavailable.\n")
        for c in comparisons:
            for warning in c.get("warnings",[]):
                fh.write(f"{c['donor']} {c['chrom']}: {warning}\n")
        fh.write("assembly_strata.tsv splits the assessment pairs by distance, variant, interval and endpoint context, lower final depth or phase source at the two endpoints. "
                 "Each section partitions the same pairs. The all_qualified row extends beyond H20961 withheld groups. "
                 "Genotype strata use the single WGS site and its own product depth independently of phase. The genotype mask covers autosomes independently of selected blocks. "
                 "Genotype disagreement is conditional on assessed WGS records. It does not measure missed variants. "
                 "pair_status.tsv partitions fixed pairs into missing matching genotype, no explicit phase, different phase run or linked.\n")
        fh.write("phase_continuity.tsv has one total row per donor and additional chromosome rows. Autosomal mean depth and fraction at 20x refer to the whole donor. "
                 "Sources were counted from the native PHS field. Absent source columns within a scanned row mean zero. "
                 "linkage_by_distance.tsv counts all same-contig pairs of eligible sites in each inclusive range. The same_ps fraction is between 0 and 1. "
                 "N50 is the inclusive span at which descending cumulative block span reaches half the sum. Overlaps between phase sets are retained.\n")
    pngs=out/"figures"
    pngs.mkdir(exist_ok=True)
    with mpl.rc_context({"font.family":"DejaVu Sans","pdf.fonttype":42,"text.color":INK,"savefig.bbox":None,
                        "axes.unicode_minus":True}), PdfPages(out/"Tet_Phasing_Validation.pdf",metadata={"Title":"Final phasing validation","Author":"Tetraploid project"}) as book:
        number=0
        def start(title,sub):
            nonlocal number
            number+=1
            return page(number,title,sub,status)
        def save(f,name):
            book.savefig(f)
            f.savefig(pngs/f"{number:02d}_{name}.png",dpi=300,facecolor="white")
            plt.close(f)
        if comparisons or not scans:
            f=start("How often does the final phase match the assembly?",
                "Local phase in each donor’s final WGS file compared with the same donor’s Eichler haplotypes on previously reserved autosomes.")
            opening(f,rows)
            save(f,"interpretation")
            f=start("Do the final haplotypes agree with each donor’s assembly?",
                "H20961 and C8861 each have matched Eichler haplotypes. Discordance uses identical local pairs within each row.")
            first(f,rows)
            save(f,"assembly_summary")
        if any(r["observed_chromosomes"] for r in historical):
            f=start("How does the final file compare with the selected recipes?",
                    "This test uses archived pair decisions from H20961’s read and population core and C8861’s Western plus Kevin model on previously reserved autosomes.")
            pairs(f,[(r["donor"]+"    "+(r["chrom"] or "All available"),r) for r in historical],180,27,"historical")
            caption(f,["The open squares here refer to the selected calibration recipe for each donor. The other pages use the common archived pre-pooling VCF for both donors.",
                       "The left panel counts linked pairs out of a fixed assessment set. On the right, lower percentages indicate stronger agreement on pairs supported by both products.",
                       "H20961 uses withheld physical assembly groups. C8861 uses all qualified blocks. The shared denominator can differ from the common panel shortlist in the original study.",
                       "Rows labeled Missing lack a checked archived pair table or final result. All available pools just the chromosomes present in this comparison. NA means no denominator.",
                       "The selected recipes were already evaluated on these chromosomes. Comparing them again is descriptive. See archived_selection.tsv for the exact numerators."])
            save(f,"selected_recipes")
        if comparisons:
            f=start("Where do the called genotypes disagree?",
                    "Each row compares a donor’s final WGS calls with that donor’s assembly. The denominator is all assessable calls in the indicated group.")
            genotype_page(f,rows,strata)
            save(f,"genotypes")
        for d in COMP:
            if not any(c["donor"]==d for c in comparisons): continue
            use=[r for r in chroms if r["donor"]==d]
            paired=[(r["chrom"]+("   *" if r["split"]=="reserved" else ""),r) for r in use]
            f=start(d+"   /   Local phase across autosomes",
                    "Asterisks identify the six chromosomes reserved in the original calibration. Every other chromosome contributed to development.")
            pairs(f,paired,174,16.8,"chrom")
            caption(f,["Blue circles show the final pooled VCF. Open squares show the archived VCF from before pooling. Compare the two symbols along the horizontal axis within each row.",
                       "Left, higher values mean more fixed assembly pairs could be phased. Right, lower values mean fewer disagreements on exactly the same pairs supported in both VCFs.",
                       "Shared pairs require matching alleles and genotypes at both ends plus a common phase set in each VCF. Each donor has a separate discordance scale.",
                       "Pairs sharing sites and blocks are correlated. The autosomes describe heterogeneity within this donor. They do not represent independent individuals.",
                       "NA indicates no comparable pairs. Missing indicates that the chromosome result was unavailable. Counts and all rates are in assembly_chromosomes.tsv."])
            save(f,d+"_autosomes")
            for split in ["reserved","all"]:
                available=[r for r in strata if r["donor"]==d and r["split"]==split]
                if not available: continue
                qualifiers="previously reserved" if split=="reserved" else "all available"
                n=sum(r["observed_chromosomes"] for r in use if split=="all" or r["split"]==split)
                f=start(d+"   /   Local phase by separation and sequence context",
                        f"Groups use {qualifiers} autosomes ({n} observed). A pair enters one row per section. The fixed denominator precedes genotype matching.")
                paired=[]
                for k in ["distance","variant","interval_context","depth"]:
                    paired.append((DESC[k],None))
                    for r in available:
                        if r["dimension"]==k:
                            label=LABELS.get(r["category"],r["category"])
                            paired.append((label,r))
                pairs(f,paired,172,min(18.6,374/max(1,len(paired)-1)),"strata")
                caption(f,["Blue circles show the final pooled VCF and open squares show the archived VCF. Higher support is broader. Lower discordance on identical pairs is better.",
                           "Assembly blocks span at most 100 kb and exclude adjacent gaps over 50 kb. Empty long bands provide no evidence about long-range correctness.",
                           "Variant class takes the more complex endpoint. Interval tags include repeats or consensus structural variants between the two anchors. SV means structural variant.",
                           "Depth uses the lower final depth across matched endpoints. Unknown includes unmatched endpoints. Depth groups depend on final calls and can therefore differ in support.",
                           "Inspect counts before comparing sparse categories. The horizontal discordance scale adapts to each page. NA indicates an undefined percentage."])
                save(f,d+"_"+split+"_strata")
        if scans:
            f=start("How far apart can two markers be and still share phase?",
                    "The curves measure continuity in the production VCFs. The matched assembly checks cover only short local pairs.")
            linkage(f,donors,scans)
            save(f,"linkage")
        for j in range(0,len(donors),14):
            roster=donors[j:j+14]
            if not any(r["donor"] in scans for r in roster): continue
            groupname="Human donors" if all(r["species"]=="human" for r in roster) else "Chimpanzee, hybrid, bonobo and orangutan donors"
            f=start(groupname+"   /   Phase continuity",
                    "How often can two eligible variants be linked? Profiles include all distance bands. Individual percentages at right show four selected bands.")
            qc(f,roster,scans)
            save(f,"continuity_"+str(1+j//14))
