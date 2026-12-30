"""Integrate chromosome-local, source-scoped phase blocks on eligible target loci."""
from collections import Counter, defaultdict

def clean(blocks):
    sizes=Counter(v[0] for v in blocks.values())
    return {k:v for k,v in blocks.items() if sizes[v[0]]>=2}

def add_blocks(base, incoming):
    """An incoming physical block survives intact even when anchor votes conflict."""
    groups=defaultdict(list)
    for k,(block,bit,_) in incoming.items():
        groups[block].append((k,bit))
    result=dict(base)
    ledger=[]
    for block,sites in groups.items():
        if len(sites)<2:
            continue
        votes=Counter((base[k][0],bit^base[k][1]) for k,bit in sites if k in base)
        if len(votes)==1:
            dest,flip=next(iter(votes))
            decision='joined'
            for k,bit in sites:
                if k not in base:
                    result[k]=(dest,bit^flip,incoming[k][2]+'_LINKED')
        else:
            decision='independent' if not votes else 'conflict_isolated'
            for k,bit in sites:
                result[k]=(block,bit,incoming[k][2])
        ledger.append((block,decision,len(sites),sum(votes.values()),dict(votes)))
    return clean(result), ledger

def integrate(population,reads,others=()):
    state=clean(population)
    decisions=[]
    for source in [*others,reads]:
        state,log=add_blocks(state,source)
        decisions.extend(log)
    first={}
    for k,(block,_,_) in state.items():
        first[block]=min(k[0],first.get(block,k[0]))
    if len(set(first.values()))!=len(first):
        raise ValueError('Composite PS collision')
    return {k:(first[block],bit,label) for k,(block,bit,label) in state.items()},decisions

def comparison(reference, candidate):
    """Adjacent reference edges keep their original denominator through comparison."""
    previous={}
    counts=Counter()
    for k,(ps,bit,_) in sorted(reference.items()):
        cur=candidate.get(k)
        counts['reference_sites']+=1
        if cur:
            counts['common_phased_sites']+=1
        if ps in previous:
            oldbit,old=previous[ps]
            counts['reference_edges']+=1
            if old and cur and old[0]==cur[0]:
                counts['assessed_pairs']+=1
                counts['relative_phase_disagreements']+=int((oldbit^bit)!=(old[1]^cur[1]))
            else:
                counts['unsupported_pairs']+=1
        previous[ps]=(bit,cur)
    return dict(counts)


def private_edges(reads, population, control, candidate):
    """Original adjacent READ pairs with at least one endpoint absent from population phase."""
    previous = {}
    counts = {label: Counter() for label in ('one_private_endpoint', 'two_private_endpoints')}
    for key, (ps, bit, _) in sorted(reads.items()):
        if ps in previous:
            old, oldbit = previous[ps]
            private = int(old not in population) + int(key not in population)
            if private:
                group = counts['one_private_endpoint' if private == 1 else 'two_private_endpoints']
                group['reference_edges'] += 1
                for label, data in (('control', control), ('candidate', candidate)):
                    a, b = data.get(old), data.get(key)
                    if a and b and a[0] == b[0]:
                        outcome = 'reversed' if (a[1] ^ b[1]) != (oldbit ^ bit) else 'retained'
                    else:
                        outcome = 'unsupported'
                    group[label + '_' + outcome] += 1
        previous[ps] = key, bit
    return {name: dict(group) for name, group in counts.items()}
