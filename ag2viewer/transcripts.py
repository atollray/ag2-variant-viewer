"""Select GENCODE transcripts using reference exon coordinates (1-based, inclusive)."""
from dataclasses import dataclass


MANE = "MANE Select"
CANONICAL = "Ensembl Canonical"


def representative_tags(rows):
    """Keep only exact transcript-level tags. Old annotations may omit the column."""
    if "tag" not in rows:
        return {}
    tags = {}
    records = rows.loc[rows.Feature == "transcript", ["transcript_id", "tag"]]
    for name, raw in records.itertuples(index=False, name=None):
        values = {v.strip() for v in str(raw).split(",")}
        if "MANE_Select" in values:
            tags[name] = MANE
        elif "Ensembl_canonical" in values:
            tags[name] = CANONICAL
    return tags


def ordered_ids(transcripts, tags):
    priority = {MANE: 0, CANONICAL: 1}
    return sorted(transcripts, key=lambda name: (priority.get(tags.get(name), 2), name))


def transcript_label(name, tags, match=None):
    return " · ".join(filter(None, (name, tags.get(name), match)))


def _overlap(exons, start, end, insertion):
    if insertion:
        # A pure insertion lies between the anchor and the following base.
        if not exons[0][0] <= start < exons[-1][1]:
            return None
        if any(start == b or start + 1 == a for a, b in exons):
            return "boundary"
        return "exon" if any(a <= start < b for a, b in exons) else "intron"
    if exons[-1][1] < start or end < exons[0][0]:
        return None
    return "exon" if any(a <= end and start <= b for a, b in exons) else "intron"


@dataclass
class Selection:
    recommended: list[str]
    matches: dict[str, str]
    exact: set[str]


def recommend(transcripts, tags, item, focus):
    """Cover each distinct partner of the focus and each SV context once.

    Both focus and exon pairs are in increasing genomic order, even on minus.
    The selection is independent of plot bounds and displayed junction labels.
    """
    if not transcripts:
        return Selection([], {}, set())
    options = ordered_ids(transcripts, tags)
    features, matches, exact = {}, {}, set()
    left_type, right_type = ("Donor", "Acceptor") if item["strand"] == "+" else ("Acceptor", "Donor")
    for name, exons in transcripts.items():
        related = set()
        if focus is not None:
            left, right = focus
            related = {(a[1], b[0]) for a, b in zip(exons, exons[1:])
                       if a[1] == left or b[0] == right}
            if focus in related:
                exact.add(name)
                matches[name] = "注目接合一致"
            elif related:
                same_left = any(x == left for x, _ in related)
                same_right = any(y == right for _, y in related)
                if same_left and same_right:
                    matches[name] = "両端が別々の接合に一致"
                else:
                    matches[name] = (left_type if same_left else right_type) + "一致"
        context = _overlap(exons, item["start"], item["end"], item["kind"] == "INSERTION")
        if context:
            related.add(context)
        features[name] = related

    # Prefer a tagged reference. Without tags, start with the most relevant
    # structure, falling back to stable ID order if nothing overlaps.
    chosen = [options[0]] if options[0] in tags else []
    seen = set(features[chosen[0]]) if chosen else set()

    def priority(name):
        missing = features[name] - seen
        partners = sum(isinstance(x, tuple) for x in missing)
        return focus in missing, partners, len(missing), len(features[name])

    while True:
        best = max(options, key=priority)
        if not features[best] - seen:
            break
        chosen.append(best)
        seen.update(features[best])
    return Selection(chosen or options[:1], matches, exact)
