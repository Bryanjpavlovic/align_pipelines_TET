"""Source-aware family integration; read phase is hard, population phase soft.

Direct parent-origin constraints orient read atoms or singleton sites. Equal
orientation brackets support local population interiors; opposite brackets do
not locate a switch and tails stay unparented. Soft graph components are
validated together before any maternal-root joins. No genotype calling occurs.
"""

from collections import Counter, defaultdict
import math
import panel_chimp_centromeres as centromeres

ALGORITHM = "source_local_brackets_readself_v2"


def _arm(key, chrom):
    if chrom not in centromeres.CENTROMERES or chrom not in centromeres.LENGTHS:
        raise ValueError("Missing native centromere metadata: " + chrom)
    pos, ref, _ = key
    if type(pos) is not int:
        raise ValueError("Noninteger allele position")
    start, end = pos - 1, pos - 1 + len(ref)
    if not 0 <= start < end <= centromeres.LENGTHS[chrom]:
        raise ValueError("Allele outside native chromosome: " + repr(key))
    lo, hi = centromeres.CENTROMERES[chrom]
    lo, hi = max(0, lo - 500000), min(centromeres.LENGTHS[chrom], hi + 500000)
    return "p" if end <= lo else "q" if start >= hi else None


def _freeze(value):
    if isinstance(value, dict):
        return tuple(sorted((k, _freeze(v)) for k, v in value.items()))
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(v) for v in value)
    return value


def _parent_records(detail):
    result = []
    for role in ("mother", "father"):
        record = detail.get("roles", {}).get(role)
        if not record:
            continue
        identities = record.get("record_ids")
        if not identities:
            identity = record.get("record_id")
            if identity is None:
                return ()
            identities = [identity]
        for identity in identities:
            if not identity:
                return ()
            result.append((role, _freeze(identity)))
    return tuple(sorted(set(result), key=repr))


class _Parity:
    """XOR union-find: x[a] XOR x[b] equals the supplied edge parity."""

    def __init__(self, size):
        self.parent = list(range(size))
        self.size = [1] * size
        self.xor = [0] * size
        self.bad = [False] * size

    def find(self, node):
        parent = self.parent[node]
        if parent != node:
            root, flip = self.find(parent)
            self.xor[node] ^= flip
            self.parent[node] = root
        return self.parent[node], self.xor[node]

    def join(self, left, right, parity):
        a, x = self.find(left)
        b, y = self.find(right)
        if a == b:
            self.bad[a] |= (x ^ y) != parity
            return
        if self.size[a] < self.size[b] or (self.size[a] == self.size[b] and a > b):
            a, b = b, a
        self.parent[b] = a
        self.xor[b] = x ^ y ^ parity
        self.size[a] += self.size[b]
        self.bad[a] |= self.bad[b]


def _validate_map(data, name):
    for key, value in data.items():
        if (
            not isinstance(key, tuple)
            or len(key) != 3
            or not isinstance(key[1], str)
            or not isinstance(key[2], str)
            or not key[1]
            or not key[2]
            or len(value) != 3
            or value[0] in (None, "", ".")
            or type(value[1]) is not int
            or value[1] not in (0, 1)
        ):
            raise ValueError("Invalid " + name + " phase tuple: " + repr((key, value)))
        try:
            hash(value[0])
        except TypeError as error:
            raise ValueError("Unhashable " + name + " phase set") from error


def integrate(population, reads, family, anchor_details, chrom, *, segment_for=None):
    """Return candidate, ledger, audit, origins using supplied evidence only.

    Maps are (one-based POS, REF, ALT)->(PS, first allele, source). In family
    the first allele explicitly means maternal allele. The caller must bind
    these canonical alleles to the unchanged master VCF before integration.
    """
    for name, data in (("population", population), ("reads", reads), ("family", family)):
        _validate_map(data, name)
    keys = sorted(set(population) | set(reads) | set(family))
    if len({k[0] for k in keys}) != len(keys):
        raise ValueError("Multiple eligible alleles at one coordinate")
    arms = {key: (segment_for(key) if segment_for is not None else _arm(key, chrom)) for key in keys}
    retained = [k for k in keys if arms[k] is not None]
    ledger, origins = [], []
    read_groups = defaultdict(list)
    for key in retained:
        if key in reads:
            read_groups[(reads[key][0], arms[key])].append(key)
    atom_keys = sorted(read_groups.values(), key=lambda values: values[0])
    atom_keys += [[key] for key in retained if key not in reads]
    atom_keys.sort(key=lambda values: values[0])
    atom, base, labels = {}, {}, {}
    atom_arm = []
    for i, members in enumerate(atom_keys):
        atom_arm.append(arms[members[0]])
        for key in members:
            atom[key] = i
            base[key] = reads[key][1] if key in reads else 0
            labels[key] = (
                reads[key][2] if key in reads else population[key][2] if key in population else family[key][2]
            )

    valid, by_atom = {}, defaultdict(list)
    for key, (_, maternal, _) in sorted(family.items()):
        detail = anchor_details.get(key, {})
        score = detail.get("orientation_log10_odds")
        records = _parent_records(detail)
        reason = None
        if not detail:
            reason = "missing_anchor_details"
        elif detail.get("maternal_allele") != maternal or detail.get("paternal_allele") != 1 - maternal:
            raise ValueError("Family maternal allele disagrees with provenance")
        elif not records:
            reason = "missing_parent_record_provenance"
        elif type(score) not in (int, float) or not math.isfinite(score) or score <= 0:
            reason = "noninformative_family_evidence"
        if arms[key] is None:
            reason = "masked_centromere_or_flank"
        origin = dict(
            chrom=chrom,
            position=key[0],
            ref=key[1],
            alt=key[2],
            maternal_allele=maternal,
            paternal_allele=1 - maternal,
            evidence_status=reason or "validated_direct_parent_origin",
            pedigree=detail.get("pedigree", "unverified"),
            score_is_calibrated_probability=False,
            orientation_error_bound=detail.get("orientation_error_bound"),
            parent_record_ids=[repr(r) for r in records],
        )
        origins.append(origin)
        if reason is None:
            valid[key] = dict(
                atom=atom[key], orientation=maternal ^ base[key], records=records, origin=origin
            )
            by_atom[atom[key]].append(key)

    # Units annotate provenance reuse; their counts never become confidence.
    valid_keys = sorted(valid)
    units = _Parity(len(valid_keys))
    seen_records = {}
    for i, key in enumerate(valid_keys):
        for record in valid[key]["records"]:
            if record in seen_records:
                units.join(i, seen_records[record], 0)
            else:
                seen_records[record] = i
    unit_members = defaultdict(list)
    for i, key in enumerate(valid_keys):
        unit_members[units.find(i)[0]].append(key)
    unit_names = {
        root: "parent_record_unit_" + str(i)
        for i, root in enumerate(sorted(unit_members, key=lambda root: unit_members[root][0]))
    }
    for i, key in enumerate(valid_keys):
        valid[key]["origin"]["provenance_unit"] = unit_names[units.find(i)[0]]

    known, quarantined = {}, set()
    for i, members in sorted(by_atom.items()):
        orientations = {valid[k]["orientation"] for k in members}
        if len(orientations) == 1:
            known[i] = next(iter(orientations))
            reason = "direct_parent_oriented_atom"
        else:
            quarantined.add(i)
            reason = "conflicting_parent_origin_atom_quarantined"
        for key in members:
            valid[key]["origin"].update(atom=i, atom_status=reason)
        ledger.append(
            dict(
                kind="atom",
                atom=i,
                chrom=chrom,
                arm=atom_arm[i],
                decision=reason,
                first=atom_keys[i][0][0],
                last=atom_keys[i][-1][0],
                read_sites=sum(k in reads for k in atom_keys[i]),
                family_anchors=len(members),
                parent_record_units=len({valid[k]["origin"]["provenance_unit"] for k in members}),
                orientation=known.get(i),
                confidence_rule="direct_unanimous_not_vote_count",
            )
        )

    pop_groups = defaultdict(list)
    for key in sorted(population):
        if arms[key] is not None:
            pop_groups[(population[key][0], arms[key])].append(key)
    edges, segment_rows = [], []

    def add_segment(members, kind, ps, arm, left=None, right=None):
        if not members:
            return
        sid = len(segment_rows)
        row = dict(
            kind="population_segment",
            segment=sid,
            chrom=chrom,
            source_ps=str(ps),
            arm=arm,
            evidence=kind,
            first=members[0][0],
            last=members[-1][0],
            sites=len(members),
            left_bracket=left[0] if left else None,
            right_bracket=right[0] if right else None,
            proposed_edges=max(0, len(members) - 1),
            accepted_edges=0,
            rejected_edges=0,
            unbracketed_family_reach_edges=0,
            incompatible_within_read_constraints=0,
            redundant_within_read_constraints=0,
            decision="no_soft_edge" if len(members) == 1 else "proposed",
        )
        segment_rows.append(row)
        for left_key, right_key in zip(members, members[1:]):
            parity = population[left_key][1] ^ population[right_key][1] ^ base[left_key] ^ base[right_key]
            if atom[left_key] == atom[right_key]:
                # READ atoms are already contracted hard constraints. A soft
                # self-relation is either redundant (0) or impossible (1).
                # Reject only the impossible source relation; it supplies no
                # inter-atom evidence and must not poison the entire graph.
                if parity:
                    row["incompatible_within_read_constraints"] += 1
                    row["rejected_edges"] += 1
                    continue
                row["redundant_within_read_constraints"] += 1
            edges.append((atom[left_key], atom[right_key], parity, sid))

    def process_run(run, ps, arm):
        if not run:
            return
        anchors = [
            (i, known[atom[k]] ^ base[k] ^ population[k][1]) for i, k in enumerate(run) if atom[k] in known
        ]
        if not anchors:
            add_segment(run, "population_only_no_parent_bracket", ps, arm)
            return
        groups = []
        for i, flip in anchors:
            if groups and groups[-1][2] == flip:
                groups[-1][1] = i
            else:
                groups.append([i, i, flip])
        add_segment(run[: groups[0][0]], "unparented_leading_tail", ps, arm)
        for start, end, _ in groups:
            if start != end:
                add_segment(run[start : end + 1], "concordant_parent_bracket", ps, arm, run[start], run[end])
        for left, right in zip(groups, groups[1:]):
            add_segment(
                run[left[1] + 1 : right[0]],
                "opposite_brackets_unresolved_interior",
                ps,
                arm,
                run[left[1]],
                run[right[0]],
            )
            ledger.append(
                dict(
                    kind="population_switch_interval",
                    chrom=chrom,
                    source_ps=str(ps),
                    arm=arm,
                    first=run[left[1]][0],
                    last=run[right[0]][0],
                    decision="opposite_parent_brackets_no_breakpoint_inferred",
                    left_flip=left[2],
                    right_flip=right[2],
                )
            )
        add_segment(run[groups[-1][1] + 1 :], "unparented_trailing_tail", ps, arm)

    for (ps, arm), members in sorted(pop_groups.items(), key=lambda item: item[1][0]):
        run = []
        for key in members:
            if atom[key] in quarantined:
                process_run(run, ps, arm)
                run = []
            else:
                run.append(key)
        process_run(run, ps, arm)

    # A read atom can be in several population PS. A bracket in one PS must
    # not indirectly parent-orient an unbounded tail or unresolved interior
    # from another PS. Reject all non-bracket constraints in any proposed
    # component reachable from direct parent constraints, then rebuild. This
    # conservative graph-wide test is independent of traversal/edge order.
    reachability = _Parity(len(atom_keys))
    for a, b, parity, _ in edges:
        reachability.join(a, b, parity)
    parent_reachable = {reachability.find(node)[0] for node in known}
    eligible_edges = []
    for a, b, parity, sid in edges:
        if (
            segment_rows[sid]["evidence"] != "concordant_parent_bracket"
            and reachability.find(a)[0] in parent_reachable
        ):
            segment_rows[sid]["rejected_edges"] += 1
            segment_rows[sid]["unbracketed_family_reach_edges"] += 1
        else:
            eligible_edges.append((a, b, parity, sid))

    # Assess ALL remaining soft components before introducing a maternal root.
    proposed = _Parity(len(atom_keys))
    for a, b, parity, _ in eligible_edges:
        proposed.join(a, b, parity)
    root_origins = {}
    for node, maternal in sorted(known.items()):
        root, flip = proposed.find(node)
        orientation = maternal ^ flip
        if root in root_origins and root_origins[root] != orientation:
            proposed.bad[root] = True
        root_origins[root] = orientation
    edge_roots = {proposed.find(a)[0] for a, _, _, _ in eligible_edges}
    rejected_roots = {root for root in edge_roots if proposed.bad[root]}
    final = _Parity(len(atom_keys))
    for a, b, parity, sid in eligible_edges:
        if proposed.find(a)[0] in rejected_roots:
            segment_rows[sid]["rejected_edges"] += 1
        else:
            final.join(a, b, parity)
            segment_rows[sid]["accepted_edges"] += 1
    for row in segment_rows:
        if row["proposed_edges"]:
            row["decision"] = (
                "unbracketed_population_component_touches_parent_constraints"
                if row["unbracketed_family_reach_edges"]
                else (
                    "rejected_inconsistent_soft_component"
                    if row["rejected_edges"] > row["incompatible_within_read_constraints"]
                    else (
                        "accepted_after_rejecting_within_read_conflict"
                        if row["incompatible_within_read_constraints"] and row["accepted_edges"]
                        else (
                            "rejected_incompatible_within_read_constraints"
                            if row["incompatible_within_read_constraints"]
                            else "accepted_consistent_soft_component"
                        )
                    )
                )
            )
    ledger.extend(segment_rows)
    for root in sorted(rejected_roots):
        ledger.append(
            dict(
                kind="soft_component",
                chrom=chrom,
                component=root,
                decision="all_soft_edges_rejected_due_to_conflict",
            )
        )

    # Family joins come after soft validation. Direct maternal origin is not
    # interpreted as support for a whole population PS orientation.
    first_family = {}
    for node, maternal in sorted(known.items()):
        arm = atom_arm[node]
        if arm in first_family:
            first, first_maternal = first_family[arm]
            final.join(first, node, first_maternal ^ maternal)
        else:
            first_family[arm] = (node, maternal)
    if any(final.bad[final.find(i)[0]] for i in range(len(atom_keys))):
        raise AssertionError("Accepted phase constraints are inconsistent")

    components = defaultdict(list)
    for key in retained:
        components[final.find(atom[key])[0]].append(key)
    family_orientation = {}
    for node, maternal in known.items():
        root, flip = final.find(node)
        orientation = maternal ^ flip
        if family_orientation.setdefault(root, orientation) != orientation:
            raise AssertionError("Final parent-origin conflict")
    accepted_segment_ids = defaultdict(set)
    for a, _, _, sid in eligible_edges:
        if proposed.find(a)[0] not in rejected_roots:
            root = final.find(a)[0]
            if root in family_orientation and segment_rows[sid]["evidence"] != "concordant_parent_bracket":
                raise AssertionError("Unbracketed population constraint acquired parent orientation")
            accepted_segment_ids[root].add(sid)
    direct_family_atoms = defaultdict(list)
    for node in sorted(known):
        direct_family_atoms[final.find(node)[0]].append(node)
    candidate = {}
    for root, members in sorted(components.items(), key=lambda item: item[1][0]):
        # Unsupported family-only sites stay unphased. A source read/population
        # singleton PS is legal and, by itself, establishes no relationship.
        emit = [k for k in members if k in reads or k in population or k in valid]
        if not emit:
            continue
        ps = min(k[0] for k in emit)
        first = min(emit)
        orient = family_orientation.get(root, final.find(atom[first])[1] ^ base[first])
        component_arms = {arms[k] for k in emit}
        if len(component_arms) != 1 or None in component_arms:
            raise AssertionError("Final component crosses centromere mask")
        for key in emit:
            candidate[key] = (ps, base[key] ^ final.find(atom[key])[1] ^ orient, labels[key])
        ledger.append(
            dict(
                kind="candidate_component",
                chrom=chrom,
                candidate_ps=ps,
                arm=next(iter(component_arms)),
                first=first[0],
                last=max(k[0] for k in emit),
                sites=len(emit),
                decision=(
                    "parent_oriented_component" if root in family_orientation else "unparented_component"
                ),
                parent_oriented=root in family_orientation,
                orientation_source=(
                    "direct_parent_constraints"
                    if root in family_orientation
                    else "first_site_allele_zero_convention"
                ),
                input_site_labels_are_provenance_not_relationship_support=True,
                read_sites=sum(k in reads for k in emit),
                population_sites=sum(k in population for k in emit),
                read_atoms=len({atom[k] for k in emit if k in reads}),
                direct_family_atoms=direct_family_atoms[root],
                direct_family_atom_count=len(direct_family_atoms[root]),
                accepted_soft_segments=sorted(accepted_segment_ids[root]),
                accepted_soft_segment_count=len(accepted_segment_ids[root]),
                parent_record_units=len({valid[k]["origin"]["provenance_unit"] for k in emit if k in valid}),
                quarantined_atoms=sorted({atom[k] for k in emit if atom[k] in quarantined}),
            )
        )

    for (source_ps, arm), members in read_groups.items():
        dest = {candidate[k][0] for k in members}
        flips = {reads[k][1] ^ candidate[k][1] for k in members}
        if len(dest) != 1 or len(flips) != 1:
            raise AssertionError("Read-supported component was split or reversed")
    source_arms = defaultdict(set)
    for key in reads:
        if arms[key] is not None:
            source_arms[reads[key][0]].add(arms[key])
    for origin in origins:
        key = (origin["position"], origin["ref"], origin["alt"])
        if key in atom:
            root = final.find(atom[key])[0]
            origin.update(
                candidate_ps=candidate[key][0] if key in candidate else None,
                candidate_first_haplotype_parent="maternal" if root in family_orientation else "unresolved",
                anchor_agrees_with_candidate=(
                    (candidate[key][1] == origin["maternal_allele"])
                    if key in candidate and root in family_orientation
                    else None
                ),
            )
    audit = dict(
        algorithm=ALGORITHM,
        chrom=chrom,
        read_preserved=True,
        read_internal_parity_preserved=True,
        read_preservation_scope="all unmasked members within each source READ PS and chromosome arm",
        read_source_components_split_at_mask=sum(len(a) > 1 for a in source_arms.values()),
        genotype_changes=0,
        genotype_audit_scope="phase-map API only; caller verifies unchanged master",
        no_mask_crossing=True,
        input_read_sites=len(reads),
        input_read_components=len({value[0] for value in reads.values()}),
        unmasked_read_sites=sum(k in reads for k in retained),
        unmasked_read_components=len(read_groups),
        candidate_sites=len(candidate),
        candidate_components=len({v[0] for v in candidate.values()}),
        input_population_sites=len(population),
        input_family_sites=len(family),
        masked_input_sites=sum(arm is None for arm in arms.values()),
        added_sites=len(set(candidate) - set(reads) - set(population)),
        unphased_unmasked_input_sites=len(set(retained) - set(candidate)),
        total_input_sites_without_candidate_phase=len(set(keys) - set(candidate)),
        family_validated_anchors=len(valid),
        family_parent_record_units=len(unit_members),
        family_oriented_atoms=len(known),
        family_conflicting_atoms=len(quarantined),
        population_segments=len(segment_rows),
        proposed_soft_edges=sum(row["proposed_edges"] for row in segment_rows),
        inter_atom_soft_edges=sum(a != b for a, b, _, _ in edges),
        incompatible_within_read_constraints=sum(
            row["incompatible_within_read_constraints"] for row in segment_rows
        ),
        redundant_within_read_constraints=sum(
            row["redundant_within_read_constraints"] for row in segment_rows
        ),
        rejected_soft_components=len(rejected_roots),
        accepted_soft_edges=sum(row["accepted_edges"] for row in segment_rows),
        rejected_soft_edges=sum(row["rejected_edges"] for row in segment_rows),
        unbracketed_family_reach_edges=sum(row["unbracketed_family_reach_edges"] for row in segment_rows),
        nonbracketed_parent_oriented_edges=0,
        score_is_calibrated_probability=False,
        candidate_site_labels="input source provenance only; candidate_component ledger records relationship support",
        decisions=dict(Counter(row["decision"] for row in ledger)),
        limitations=[
            "Direct parent genotype errors can propagate within an oriented read atom",
            "Equal parent-origin brackets cannot detect two intervening population switches",
            "Unresolved intervals deliberately lose links to their bounding anchors",
            "Unbracketed soft components touching parent constraints are conservatively omitted",
            "Shared parent records and library errors are not independent observations",
        ],
    )
    if audit["proposed_soft_edges"] != (audit["accepted_soft_edges"] + audit["rejected_soft_edges"]):
        raise AssertionError("Population constraint decisions do not reconcile")
    if audit["proposed_soft_edges"] != (
        audit["inter_atom_soft_edges"]
        + audit["incompatible_within_read_constraints"]
        + audit["redundant_within_read_constraints"]
    ):
        raise AssertionError("Population constraint types do not reconcile")
    return candidate, ledger, audit, origins
