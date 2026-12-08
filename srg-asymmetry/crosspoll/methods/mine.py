# Method-level mining: papers OUTSIDE combinatorics that settled a large finite question
# with a reduction plus a finite / certified computation. Scores abstract + extracted result sentences.
import json, re, sys, collections
FIN = re.compile(r"exhaustive|computer[- ]assisted|computer[- ]aided|machine[- ]checked|formally verified|formal(?:ly)? (?:proof|verification)|\bLean ?4?\b|\bCoq\b|\bIsabelle\b|\bDRAT\b|\bLRAT\b|proof checker|certif(?:y|ied|icate)|interval arithmetic|validated numerics|rigorous(?:ly)? (?:verified|computed|numerics)", re.I)
RED = re.compile(r"symmetry[- ]breaking|isomorph(?:ism)?[- ]free|canonical (?:augmentation|form|labell?ing)|orderly generation|cube[- ]and[- ]conquer|SAT modulo symmetr|\bSMS\b|orbit(?:al)? (?:fixing|reduction)|orbitope|branch[- ]and[- ](?:bound|price|cut)|pruning|CEGAR|abstraction[- ]refinement|Gaussian elimination|\bXOR\b|Gr[oö]bner|lattice reduction|\bLLL\b|\bBKZ\b|dynamic programming|transfer[- ]matrix|tensor[- ]network contraction|decision diagram|\bBDDs?\b|\bZDDs?\b|model counting|#SAT|knowledge compilation|column generation|Benders|lazy clause|propagator|SAT\+CAS|computer algebra system|incremental SAT|proof (?:system|complexity)|cutting planes|pseudo-?Boolean|MaxSAT|divide[- ]and[- ]conquer|reduction to (?:finitely|a finite)", re.I)
BIG = re.compile(r"10\^\{?\s*(?:9|1\d|2\d)\b|\bbillions?\b|\btrillions?\b|CPU[- ](?:hours|years|days)|core[- ]hours|petabytes?|terabytes?|\bTB\b", re.I)
NONEX = re.compile(r"does not exist|do not exist|no such|non-?existence|impossib|there (?:is|are) no\b|classif(?:y|ication) (?:of )?all|complete classification|there are exactly|settl(?:e|es|ed|ing)|resolv(?:e|es|ed|ing) (?:a|the|an) (?:long|open|conjecture|question)|open (?:problem|question) (?:of|posed)|we (?:prove|show) that no", re.I)
INSIDE = {'math.CO', 'cs.DM'}
abs_ = {}
with open('corpus/corpus.jsonl') as f:
    for l in f:
        r = json.loads(l)
        cats = r.get('categories') or ''
        if isinstance(cats, str): cats = cats.split()
        abs_[r['id']] = (cats, r.get('title', ''), r.get('abstract', ''))
out = []
with open('ft/results.jsonl') as f:
    for l in f:
        r = json.loads(l)
        a = abs_.get(r['id'])
        if not a: continue
        cats, title, ab = a
        if not cats or cats[0] in INSIDE: continue
        res = r.get('res') or ''
        if not isinstance(res, str): res = ' '.join(map(str, res))
        text = title + ' ' + ab + ' ' + res[:60000]
        f1 = len(FIN.findall(text)); f2 = len(RED.findall(text)); f3 = len(BIG.findall(text)); f4 = len(NONEX.findall(ab + ' ' + title))
        if f1 and f2 and (f3 or f4):
            score = min(f1, 6) + min(f2, 6) + 2 * min(f3, 3) + 3 * min(f4, 2)
            out.append((score, r['id'], cats[0], title[:140], f1, f2, f3, f4))
out.sort(reverse=True)
json.dump(out, open('methods/candidates.json', 'w'))
print(len(out), 'candidates; by primary category:', collections.Counter(o[2] for o in out).most_common(18))
for o in out[:70]: print(o[0], o[1], o[2], '|', o[3])
