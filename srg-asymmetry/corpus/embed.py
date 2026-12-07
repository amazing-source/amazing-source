"""Embed title + abstract of every corpus record with a static embedding model (model2vec potion-base-32M, 512-dim).
Usage: python3 embed.py   -> emb/all.npy (float16, row-normalised)"""
import json, numpy as np
from model2vec import StaticModel
m = StaticModel.from_pretrained('minishlab/potion-base-32M')
docs = [json.loads(l) for l in open('corpus.jsonl')]
E = m.encode([r['title'] + '. ' + r['abstract'] for r in docs], batch_size=2048).astype(np.float32)
E /= np.linalg.norm(E, axis=1, keepdims=True) + 1e-9
np.save('emb/all.npy', E.astype(np.float16)); print(E.shape)
