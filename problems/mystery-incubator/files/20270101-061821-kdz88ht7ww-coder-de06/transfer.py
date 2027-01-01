#!/usr/bin/env python3
"""Test whether repeated obverse sequences predict reverse labels and sums.

Python 3.9+, standard library only. Run python transfer.py FILE.atf [--literal]
[--details]. Supply the original CDLI Proto-Elamite export, byte for byte.
The discovery sample is drawn from the entire export before field parsing.

BEST ranks packets by copies, distinct nonfinal labels, longest tandem run,
then descending final label and prefix. POS aligns BEST to the reverse end.
ID instead looks anywhere for a unique matching reverse label. LOO transfers
a verified donor offset for any shared packet, without selecting on target
amounts. SH lists unique reverse matches on shared packets before donor
selection. CHECK and carry are retrospective diagnostics outside scoring.

Detailed POS rows give tablet, predicted label, reverse field, observed label,
label verdict, then amount verdict and predicted/observed values for complete
copies and again for all same-label obverse fields. ID omits observed label
and label verdict. + means agreement, - disagreement, ? unresolved. Display
rounds to six significant digits. All decisions use integer sixtieths.
"""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import re
from typing import NamedTuple


DIGEST = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
EXCLUDED = {"P008212", "P009204"}
CONTROLS = ("P008020", "P009048")  # alignment example and focal case
WEIGHTS = {
    "S": {"01": 60, "14": 600, "45": 36000, "34": 3600, "08A": 30, "08B": 30},
    "C": {"01": 60, "14": 360, "45": 3600, "34": 10800, "39B": 12,
          "24": 6, "30C": 2, "30D": 1, "08A": 30, "08B": 30},
    "B": {"01": 60, "14": 600, "34": 3600, "51": 7200, "54": 72000},
}


class Field(NamedTuple):
    number: str
    label: str
    amount: str


def corpus(path, literal):
    blob = path.read_bytes()
    if sha256(blob).hexdigest() != DIGEST:
        raise ValueError(f"ATF SHA-256 mismatch, expected {DIGEST}")
    texts = {}
    for record in re.split(r"(?m)^&", blob.decode("utf-8"))[1:]:
        pid = record.split()[0]
        bucket = int(sha256(pid.encode("ascii")).hexdigest()[:8], 16) % 100
        if pid in EXCLUDED or bucket >= 65:
            continue
        if pid in texts:
            raise ValueError(f"duplicate eligible record {pid}")
        texts[pid] = parse(record, literal)
    if len(texts) != 1016:
        raise ValueError(f"expected 1016 eligible records, found {len(texts)}")
    return texts


def parse(record, literal):
    """Keep transcription order across columns and breaks. Skip marked headers."""
    sides = {"@obverse": [], "@reverse": []}
    face = ""
    lines = record.splitlines()
    for raw, following in zip(lines, lines[1:] + [""]):
        if following.strip().startswith("# header"):
            continue
        line = raw.strip()
        if line.startswith("@") and not line.startswith("@column"):
            face = line.split()[0]
        if face not in sides or not re.match(r"^\d", line):
            continue
        number, _, body = line.partition(" ")
        prefix, comma, amount = body.partition(",")
        if not comma:
            match = re.search(r"(?<!\S)\[?\d+\(N", body)
            if not match:
                continue
            prefix, amount = body[:match.start()], body[match.start():]
        tokens = prefix.split()
        if face == "@obverse" and not tokens and re.search(r"\d+\(N", amount):
            continue
        last = tokens[-1] if tokens else ""
        if not literal:
            last = last.strip("#?![]")
        label = last if re.match(r"^(?:M\d|\|.*M\d)", last) else "?"
        sides[face].append(Field(number.rstrip("."), label, amount.strip()))
    return sides["@obverse"], sides["@reverse"]


def value(amount, weights):
    if not amount:
        return None
    total = 0
    for token in amount.split():
        match = re.fullmatch(r"\[?(\d+)\(N(\w+)\)[#?!\]]*", token)
        if not match or match[2] not in weights:
            return None
        total += int(match[1]) * weights[match[2]]
    return total


def score(source, target):
    """Abstain if no system covers every term or equality verdicts conflict."""
    votes, pairs = set(), []
    for name, weights in WEIGHTS.items():
        parts = [value(row.amount, weights) for row in source]
        actual = value(target.amount, weights)
        if actual is None or None in parts:
            continue
        predicted = sum(parts)
        votes.add(predicted == actual)
        pairs.append(f"{name}{predicted / 60:g}/{actual / 60:g}")
    status = "+" if votes == {True} else "-" if votes == {False} else "?"
    return status, ",".join(pairs)


def packets(rows):
    """Enumerate repeated suffixes ending at an anchor, never crossing it."""
    labels = tuple(row.label for row in rows)
    keys = {x for x, n in Counter(labels).items() if n >= 2 and x != "?"}
    previous, starts = {}, defaultdict(list)
    for end, anchor in enumerate(labels):
        if anchor not in keys:
            continue
        for start in range(end - 1, previous.get(anchor, -1), -1):
            if labels[start] not in keys:
                break
            starts[labels[start:end + 1]].append(start)
        previous[anchor] = end
    for packet, indices in starts.items():
        if len(indices) < 2:
            continue
        streak = {}
        for i in indices:
            streak[i] = 1 + streak.get(i - len(packet), 0)
        rank = (len(indices), len(set(packet[:-1])), max(streak.values()),
                packet[-1], packet[:-1])
        yield rank, packet, indices


def verdicts(counts):
    return " ".join(f"{key}={counts[key]}" for key in "+-?")


def alignment(texts, best, shared, details):
    counts, labels, amounts, identities = Counter(), Counter(), Counter(), Counter()
    full, joint = [], set()
    for pid, packet in sorted(best.items()):
        if pid in CONTROLS:
            continue
        obv, rev = texts[pid]
        indices = shared[packet][pid]
        size = len(packet)
        counts["texts"] += 1
        counts["reverse"] += bool(rev)
        counts["enough"] += len(rev) >= size
        hits = both = 0
        for j, label in enumerate(packet):
            source = [obv[i + j] for i in indices]
            pooled = [row for row in obv if row.label == label]
            matches = [row for row in rev if row.label == label]
            if len(matches) == 1:
                row = matches[0]
                result, alternative = score(source, row), score(pooled, row)
                identities[result[0]] += 1
                counts["also_pooled"] += result[0] == alternative[0] == "+"
                if details:
                    print("ID", pid, label, row.number, *result, *alternative)
            if len(rev) < size - j:
                continue
            row = rev[j - size]
            role = "?" if row.label == "?" else "+" if row.label == label else "-"
            result = score(source, row)
            labels[role] += 1
            amounts[result[0]] += 1
            counts["backward"] += row.label == packet[-1 - j]
            hits += role == "+"
            if role == result[0] == "+":
                joint.add(pid)
                both += 1
            if details:
                print("POS", pid, label, row.number, row.label, role,
                      *result, *score(pooled, row))
        if hits == size:
            full.append(pid)
        counts["full_joint"] += both == size
        counts["joint"] += both
    print("Alignment", dict(counts))
    print("Full labels", *full)
    print("Joint tablets", *sorted(joint))
    print("Positions", sum(labels.values()), "labels", verdicts(labels),
          "amounts", verdicts(amounts))
    print("Unique matching label, amounts", verdicts(identities))


def transfer(texts, shared, details):
    """Keep overlapping predictions, also count distinct requested offsets."""
    requests, targets, outcomes = set(), set(), Counter()
    for packet, members in sorted(shared.items()):
        if len(members) < 2:
            continue
        verified = defaultdict(list)
        for donor, starts in sorted(members.items()):
            obv, rev = texts[donor]
            evidence_rows = []
            for j, label in enumerate(packet):
                ix = [i for i, row in enumerate(rev) if row.label == label]
                if len(ix) != 1:
                    continue
                source = [obv[i + j] for i in starts]
                row = rev[ix[0]]
                comparison = score(source, row)
                evidence_rows.append((label, row.number, comparison))
                if comparison[0] == "+":
                    verified[j].append((donor, ix[0] - len(rev)))
            if details and rev:
                print("SH", donor, *packet, evidence_rows)
        for j, label in enumerate(packet):
            for donor, offset in verified[j]:
                for target in sorted(set(members) - {donor}):
                    requests.add((target, offset))
                    targets.add(target)
                    front, back = texts[target]
                    evidence = "absent"
                    outcome = "absent"
                    if len(back) >= -offset:
                        row = back[offset]
                        result = score([front[i + j] for i in members[target]], row)
                        evidence = (row[:2], result)
                        outcome = "unknown" if row.label == "?" else "wrong"
                        if row.label == label:
                            outcome = "same_label_sum" + result[0]
                    outcomes[outcome] += 1
                    print("LOO", donor, target, packet, label, offset, evidence)
    print("Transfers", sum(outcomes.values()), "requested offsets", len(requests),
          "targets", len(targets), dict(outcomes))


def checks(texts, best, shared):
    for pid in (*CONTROLS, "P008905", "P009343", "P009028", "P009041"):
        if pid not in best:
            print("CHECK", pid, "no packet")
            continue
        packet = best[pid]
        obv, rev = texts[pid]
        indices = shared[packet][pid]
        print("CHECK", pid, packet, [obv[i].number for i in indices])
        for j, label in enumerate(packet):
            for row in rev:
                if row.label == label:
                    print(label, row.number, score([obv[i + j] for i in indices], row),
                          score([r for r in obv if r.label == label], row))
        if pid == "P009343":
            for row in rev[9:]:
                print("carry", row.label,
                      score([r for r in obv + rev[:9] if r.label == row.label], row))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("atf", type=Path, help="original unmodified ATF export")
    parser.add_argument("--literal", action="store_true", help="retain label edge marks")
    parser.add_argument("--details", action="store_true", help="print BEST, ID, POS and SH rows")
    args = parser.parse_args()
    try:
        texts = corpus(args.atf, args.literal)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print("SHA256", DIGEST, "eligible", len(texts), "literal", args.literal)
    shared, best = defaultdict(dict), {}
    for pid, (obv, _) in sorted(texts.items()):
        candidates = list(packets(obv))
        for rank, packet, indices in candidates:
            shared[packet][pid] = indices
        if candidates:
            rank, best[pid], _ = max(candidates)
            if args.details:
                print("BEST", pid, *rank[:3], *best[pid])
    distribution = Counter(map(len, shared.values()))
    print("Packet-tablet pairs", sum(map(len, shared.values())), "tablets", len(best),
          "strings", len(shared), "by tablet count", dict(sorted(distribution.items())))
    alignment(texts, best, shared, args.details)
    transfer(texts, shared, args.details)
    checks(texts, best, shared)


if __name__ == "__main__":
    main()
