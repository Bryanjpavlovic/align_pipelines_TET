"""Integrate chromosome-local, source-scoped phase blocks on eligible target loci."""

from collections import Counter, defaultdict


def clean(blocks):
    sizes = Counter(v[0] for v in blocks.values())
    return {k: v for k, v in blocks.items() if sizes[v[0]] >= 2}


def add_blocks(base, incoming):
    """An incoming physical block survives intact even when anchor votes conflict."""
    groups = defaultdict(list)
    for k, (block, bit, _) in incoming.items():
        groups[block].append((k, bit))
    result = dict(base)
    ledger = []
    for block, sites in groups.items():
        if len(sites) < 2:
            continue
        votes = Counter((base[k][0], bit ^ base[k][1]) for k, bit in sites if k in base)
        if len(votes) == 1:
            dest, flip = next(iter(votes))
            decision = "joined"
            for k, bit in sites:
                if k not in base:
                    result[k] = (dest, bit ^ flip, incoming[k][2] + "_LINKED")
        else:
            decision = "independent" if not votes else "conflict_isolated"
            for k, bit in sites:
                result[k] = (block, bit, incoming[k][2])
        ledger.append((block, decision, len(sites), sum(votes.values()), dict(votes)))
    return clean(result), ledger


def integrate(population, reads, others=()):
    state = clean(population)
    decisions = []
    for source in [*others, reads]:
        state, log = add_blocks(state, source)
        decisions.extend(log)
    first = {}
    for k, (block, _, _) in state.items():
        first[block] = min(k[0], first.get(block, k[0]))
    if len(set(first.values())) != len(first):
        raise ValueError("Composite PS collision")
    return {k: (first[block], bit, label) for k, (block, bit, label) in state.items()}, decisions
