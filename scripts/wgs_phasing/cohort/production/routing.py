"""Read-only discovery and single-node placement rules for phasing recovery."""

from datetime import datetime, timezone
import re
import subprocess


BACKGROUND = {"pika": "background_pika", "char": "background_char"}
SINFO = ("sinfo", "--local", "--all", "--Node", "--noheader", "--format=%N|%P|%a|%T")
PARTITIONS = ("scontrol", "-o", "show", "partition")
CONFIG = ("scontrol", "show", "config")


def _read(argv):
    result = subprocess.run(argv, text=True, capture_output=True, timeout=30)
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or f"exit {result.returncode}")
    return result.stdout


def _assess(node, rows, partition, config):
    name = BACKGROUND[node]
    pairs = [row for row in rows if row["node"] == node and row["partition"] == name]
    if len(pairs) != 1 or not partition:
        return "unresolved", f"Live membership or partition details missing for {node}/{name}"
    row = pairs[0]
    nodes = partition.get("Nodes", "")
    if not nodes:
        return "unresolved", "Missing Nodes field in live partition details"
    if nodes.upper() != "ALL" and "[" not in nodes and node not in nodes.split(","):
        return "unresolved", "sinfo and scontrol disagree about node membership"
    if not row["availability"] or not partition.get("State") or not row["node_state"]:
        return "unresolved", "Live partition or node state is missing"
    if row["availability"].lower() != "up" or partition["State"].upper() != "UP":
        return "unavailable", f"Partition state {partition['State']}, sinfo availability {row['availability']}"
    state = row["node_state"].lower()
    if state.rstrip("+") not in {"idle", "allocated", "mixed", "completing", "reserved", "planned"}:
        return "unavailable", f"Node state {state}"
    if not config.get("PreemptType") or not config.get("PreemptMode") or not partition.get("PreemptMode"):
        return "unresolved", "Live preemption settings are incomplete"
    cluster_modes = set(config["PreemptMode"].upper().split(","))
    part_modes = set(partition["PreemptMode"].upper().split(","))
    if part_modes == {"CLUSTER"}:
        part_modes = cluster_modes
    if (config["PreemptType"].lower() != "preempt/partition_prio"
            or "GANG" not in cluster_modes or "SUSPEND" not in part_modes):
        return "policy_mismatch", "Live settings do not confirm partition-based suspend and resume"
    return "verified", "Membership, partition availability and suspend/resume policy confirmed"


def discover(read=None):
    """Return independent live observations; partial command failures stay visible."""
    read = read or _read
    warnings = []
    outputs = {}
    for command in (SINFO, PARTITIONS, CONFIG):
        try:
            outputs[command] = read(command)
        except (OSError, RuntimeError, subprocess.SubprocessError) as exc:
            warnings.append(f"{' '.join(command)}: {exc}")
            outputs[command] = ""

    rows = []
    for line in outputs[SINFO].splitlines():
        if not line.strip():
            continue
        fields = [field.strip() for field in line.split("|")]
        if len(fields) != 4:
            warnings.append(f"Unexpected sinfo record: {line}")
            continue
        node, name, avail, state = fields
        rows.append(dict(node=node, partition=name.rstrip("*"), availability=avail, node_state=state))

    partitions = {}
    for line in outputs[PARTITIONS].splitlines():
        values = dict(re.findall(r"(?:^|\s)([A-Za-z]+)=(\S+)", line))
        if values.get("PartitionName"):
            partitions[values["PartitionName"]] = {
                k: values[k] for k in ("Nodes", "State", "PreemptMode", "PriorityTier", "MaxTime")
                if k in values
            }
    config = dict(re.findall(r"^\s*(PreemptType|PreemptMode)\s*=\s*(\S+)", outputs[CONFIG], re.M))
    routes = {}
    for node, name in BACKGROUND.items():
        status, reason = _assess(node, rows, partitions.get(name), config)
        routes[node] = dict(partition=name, status=status, reason=reason)
        if status == "verified":
            routes[node]["args"] = [f"--partition={name}", f"--nodelist={node}", "--nodes=1"]
    return dict(observed_at=datetime.now(timezone.utc).isoformat(), membership=rows,
                partitions=partitions, config=config, routes=routes, warnings=warnings)


def route_args(report, node=None, partition=None):
    """Build the sole placement options for one recovery allocation at submission time.

    A Pika target takes precedence over the run's saved foreground partition.
    All foreground/default placements explicitly exclude Pika.
    """
    for selector in (node, partition):
        if selector is not None and not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", selector):
            raise ValueError(f"Expected one literal node or partition, got {selector!r}")
    by_partition = {p: n for n, p in BACKGROUND.items()}
    if partition in by_partition:
        named_node = by_partition[partition]
        if node and named_node != node:
            raise ValueError(f"Conflicting node {node} and background partition {partition}")
        node = named_node
    if node == "pika" or partition in by_partition:
        route = report["routes"][node]
        if route["status"] != "verified":
            raise ValueError(f"{node}/{route['partition']}: {route['status']} ({route['reason']})")
        return list(route["args"])
    args = ["--exclude=pika"]
    if partition:
        args.append(f"--partition={partition}")
    if node:
        args.extend((f"--nodelist={node}", "--nodes=1"))
    return args
