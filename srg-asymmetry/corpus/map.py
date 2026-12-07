"""Global map of the corpus + problem-relevance ranking.
  cluster_map.txt : K clusters (spherical k-means on embeddings) grouped into super-clusters; per cluster: size,
                    main categories, distinctive terms (class TF-IDF), 3 most central titles.
  probes_top.txt  : for each probe text (an aspect of srg(196,39,2,9) or a method family), the 40 nearest papers.
  relevance.tsv   : every paper with its best probe score (for tiered reading).
Usage: python3 map.py K"""
import glob, json, sys, collections, numpy as np, re
from sklearn.cluster import MiniBatchKMeans
from sklearn.feature_extraction.text import TfidfVectorizer
K = int(sys.argv[1]) if len(sys.argv) > 1 else 800
docs = [json.loads(l) for l in open('corpus.jsonl')]
E = np.load('emb/all.npy').astype(np.float32)
assert len(E) == len(docs), (len(E), len(docs))
km = MiniBatchKMeans(K, batch_size=8192, n_init=3, random_state=0, max_iter=200).fit(E)
lab = km.labels_; C = km.cluster_centers_ / np.linalg.norm(km.cluster_centers_, axis=1, keepdims=True)
sup = MiniBatchKMeans(max(10, K // 20), n_init=5, random_state=0).fit(C).labels_
# class TF-IDF: one pseudo-document per cluster
texts = collections.defaultdict(list)
for r, l in zip(docs, lab): texts[l].append(r['title'] + ' ' + r['abstract'])
tf = TfidfVectorizer(stop_words='english', ngram_range=(1, 2), min_df=2, max_df=0.3, sublinear_tf=True,
                     token_pattern=r'(?u)\b[a-zA-Z][a-zA-Z\-]{2,}\b')
X = tf.fit_transform([' '.join(texts[k]) for k in range(K)]); vocab = np.array(tf.get_feature_names_out())
with open('cluster_map.txt', 'w') as f:
    for s in sorted(set(sup)):
        ks = [k for k in range(K) if sup[k] == s]
        f.write(f'=== super-cluster {s}: {sum((lab == k).sum() for k in ks)} papers ===\n')
        for k in sorted(ks, key=lambda k: -(lab == k).sum()):
            idx = np.nonzero(lab == k)[0]
            cats = collections.Counter(docs[i]['categories'].split()[0] for i in idx).most_common(3)
            terms = vocab[np.argsort(-X[k].toarray()[0])[:10]]
            cen = idx[np.argsort(-(E[idx] @ C[k]))[:3]]
            f.write(f'[c{k} n={len(idx)}] {" ".join(c for c, _ in cats)} | {", ".join(terms)}\n')
            for i in cen: f.write(f'    {docs[i]["id"]} {docs[i]["title"][:110]}\n')
np.save('labels.npy', lab)
# probes
probes = [l.strip() for l in open('probes.txt') if l.strip() and not l.startswith('#')]
from model2vec import StaticModel
P = StaticModel.from_pretrained('minishlab/potion-base-32M').encode(probes).astype(np.float32)
P /= np.linalg.norm(P, axis=1, keepdims=True)
S = E @ P.T
with open('probes_top.txt', 'w') as f:
    for j, p in enumerate(probes):
        f.write(f'### PROBE {j}: {p[:150]}\n')
        for i in np.argsort(-S[:, j])[:40]:
            f.write(f'  {S[i, j]:.3f} {docs[i]["id"]} [{docs[i]["categories"].split()[0]}] {docs[i]["title"][:120]}\n')
best = S.max(1); arg = S.argmax(1)
with open('relevance.tsv', 'w') as f:
    for i in np.argsort(-best):
        f.write(f'{docs[i]["id"]}\t{best[i]:.4f}\t{arg[i]}\t{docs[i]["categories"]}\t{docs[i]["title"]}\n')
print('done', K, 'clusters;', len(probes), 'probes')
