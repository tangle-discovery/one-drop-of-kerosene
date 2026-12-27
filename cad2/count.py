#!/usr/bin/env python
"""How dense is it? Pieces, kinds and triangles by module, from the built files."""
import kit
P=K=S=0; seen=set()
for n in kit.modules():
    L,g=kit.load(n); p=sum(q['n'] for q in g['parts']); k={q['name'] for q in g['parts']}; t=sum(q['tris'] for q in g['parts']); P+=p; S+=t; seen|=k; print(f'{n:10} {p:6,} pieces {len(k):4} kinds {t:9,} triangles stored')
print(f'{"whole":10} {P:6,} pieces {len(seen):4} kinds {S:9,} triangles stored')
