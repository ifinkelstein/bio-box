"""Host profile: the resource caps of a shared machine, loaded from YAML (card C-01)."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import yaml

_TYPES = {"int": int, "str": str, "bool": bool}


@dataclasses.dataclass(frozen=True)
class Profile:
    max_threads_day: int
    max_threads_night: int
    mem_scope: str
    tmp: str
    durable: str
    bulk: str
    nice_monolithic: int
    nice_fanout: int
    day_start_hour: int
    day_end_hour: int
    cpu_min_per_process: int
    small_file_floor_bytes: int
    # Card C-07: true where every step and search worker must run under a memory cap. run-step and
    # the search runner then refuse to start when they can neither open a systemd scope nor find a
    # cgroup memory.max above them (inside the image: launch with scripts/pod_run.sh). Optional.
    require_mem_cap: bool = False
    # The most CPU-minutes one clustering call may be estimated at when no number of parts fits it and it runs as
    # one process (DEC-29, card B-45): the only exemption from `cpu_min_per_process`. Optional: a profile without
    # it (or with null) gives none, and such a call is refused. (Until card B-42 it also capped a release
    # clustered in one process, DEC-25: that exemption has ended; a release over the budget clusters in parts.)
    cluster_cpu_min_max: int | None = None
    # DEC-98 (2), card A-35: optional cold-tier directory for completed stages' >= small_file_floor_bytes heavy
    # files (`bio-box stage tier`); unset (`None`) on hosts that keep all stage files hot on local NVMe.
    cold_stages: str | None = None
    # Card B-82: on a host with threads to spare, ingest runs as card B-30's batch processes when its one-process
    # estimate is above this many CPU-minutes (as well as above SHARD_MARGIN of the budget), and its pass-1 shards
    # are cut to about one per thread of the profile's cap (`stage._pass1_bytes`). Optional: a profile without it
    # (or with null) keeps the rule before card B-82, byte for byte (the pod's).
    ingest_batch_above_cpu_min: int | None = None
    # Card B-84: the MinCED processes at once of the CRISPR steps (`biobox.stage.crispr_cpus`), at most `--threads`;
    # set, the default CRISPR step also runs beside gene calling (`biobox.stage`, "CRISPR arrays"). Optional: a profile
    # without it (or with null) gives the CRISPR steps `--scan-cpus` and runs them in their slots, as before the card.
    crispr_cpus: int | None = None
    # Card B-86a (DEC-109 (4), planning/design/B-86_idle_backfill.md §2.3): the idle-capacity backfill's systemd slice
    # under the account's user manager. `run-step` leaves the account's processes in exactly that slice
    # (`/user.slice/user-<uid>.slice/user@<uid>.service/<backfill_slice>/<unit>/...`, `runstep.measure_cpu`) out of
    # what it subtracts from the cap, and reports them. A unit name ending in `.slice` with no `/` and no `-`: systemd
    # nests a slice named `a-b.slice` inside `a.slice`, so a dashed name would never sit directly under the user
    # manager and nothing would be left out. Optional: a profile without it (or with null) has no backfill and counts
    # every process of the account, as before the card (the pod's, DEC-109 (5)).
    backfill_slice: str | None = None
    # Card B-86a: the backfill slice's `MemoryMax=` (systemd byte syntax, e.g. `32G`), set by its controller (B-86b).
    backfill_mem_max: str | None = None
    # Card B-86a: the backfill root its scans publish to (design §3.2; B-86c); unset: `<tmp>/backfill/root`.
    backfill_root: str | None = None
    # Card B-91: the threads of a clustering step that runs alone in clustering in parts (each call run whole or its
    # join, a one-process DEC-29 call, a `.cut`, a level's finish, the final `cluster`; `biobox.stage`,
    # `cluster_serial_threads`): this many, at most the allowance at its launch, never below `--threads`, kmermatcher
    # at most `KMERMATCHER_THREAD_KNEE`. Optional: a profile without it (or with null) gives those steps `--threads`,
    # as before the card (the pod's).
    cluster_serial_threads: int | None = None
    # Card B-96 (DEC-117): the two levels' finishes of clustering in parts (`cluster.finish.nr90`, `cluster.finish.nr50`,
    # each its card B-78b steps) run at the same time, their threads together within the allowance (`biobox.stage`,
    # `_cluster_in_parts`). Optional: a profile without it (or with false) finishes NR90, then NR50 (DEC-77 (4)), as
    # before the card (the pod's: its scratch cap needs NR90's intermediates freed before NR50's finish).
    cluster_finish_concurrent: bool = False

    def __post_init__(self) -> None:
        t = self.cluster_serial_threads
        if t is not None and (isinstance(t, bool) or not isinstance(t, int) or t < 1):
            raise ValueError(f"key 'cluster_serial_threads' must be a thread count of at least 1, got {t!r}")
        s = self.backfill_slice
        if s is not None and not (isinstance(s, str) and s.endswith(".slice") and len(s) > len(".slice")
                                  and "/" not in s and "-" not in s):
            raise ValueError(f"key 'backfill_slice' must be a slice unit name directly under the user manager "
                             f"(ending in .slice, with no '/' and no '-'), got {s!r}")

    def threads_at(self, hour: int, weekday: int = 0) -> int:
        """Thread cap at a local hour (0-23) and weekday (Monday = 0): the day cap on Monday to
        Friday in [day_start_hour, day_end_hour), the night cap otherwise. The night cap is also
        conditional on no other compute running, which the caller checks (run-step)."""
        day = weekday < 5 and self.day_start_hour <= hour < self.day_end_hour
        return self.max_threads_day if day else self.max_threads_night


def load(path: str | Path) -> Profile:
    """Load and check a profile: every key without a default is required, no unknown keys, and
    each value has its field's type (a bool is not an int, an int is not a bool). A field typed
    `<type> | None` also takes null, which is its default (`build-stage` writes the profile back out
    for its shard processes with every field, nulls included)."""
    data = yaml.safe_load(Path(path).read_text())
    if not isinstance(data, dict):
        raise ValueError(f"{path}: profile must be a mapping")
    fields = {f.name: f for f in dataclasses.fields(Profile)}
    for key in data:
        if key not in fields:
            raise ValueError(f"{path}: unknown key {key!r}")
    for key, f in fields.items():
        if key not in data and f.default is dataclasses.MISSING:
            raise ValueError(f"{path}: missing key {key!r}")
    for key, value in data.items():
        name = fields[key].type if isinstance(fields[key].type, str) else fields[key].type.__name__
        if name.endswith(" | None"):
            if value is None:
                continue
            name = name.removesuffix(" | None")
        want = _TYPES[name]
        if not isinstance(value, want) or (want is not bool and isinstance(value, bool)):
            raise ValueError(f"{path}: key {key!r} must be {want.__name__}, got {type(value).__name__}")
    return Profile(**data)
