"""Sorted BED interval index shared by the three chimera classifiers."""
import bisect

from gz_io import open_read


def load_bed(path, n_extra=0):
    """Return {chrom: (feats, max_end)}, where `feats` is a list of
    (start, end, extras_tuple) sorted by start, and `max_end[i]` is the
    running maximum end coordinate over feats[0..i] -- used by overlapping()
    for a correct (not just "usually correct") interval overlap query.
    """
    raw = {}
    with open_read(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            chrom, start, end = cols[0], int(cols[1]), int(cols[2])
            extras = tuple(cols[3 : 6 + n_extra])
            raw.setdefault(chrom, []).append((start, end, extras))

    tracks = {}
    for chrom, feats in raw.items():
        feats.sort()  # by start (tuples compare element-wise)
        running = float("-inf")
        max_end = []
        for _, e, _ in feats:
            running = max(running, e)
            max_end.append(running)
        tracks[chrom] = (feats, max_end)
    return tracks


def overlapping(track, chrom, start0, end0):
    """Features in `track` whose [start, end) overlaps [start0, end0).

    Correct for arbitrarily long/nested/overlapping features, not just the
    common case: `max_end` (built in load_bed) is non-decreasing by
    construction, so bisecting on it finds the leftmost feature whose span
    -- or whose *any preceding* feature's span -- could possibly reach past
    start0, without missing long features that start well before start0 or
    short features sandwiched between them.
    """
    if chrom not in track:
        return []
    feats, max_end = track[chrom]
    lo = bisect.bisect_right(max_end, start0)
    hits = []
    for i in range(lo, len(feats)):
        s, e, extras = feats[i]
        if s >= end0:
            break
        if e > start0:
            hits.append((s, e, extras))
    return hits
