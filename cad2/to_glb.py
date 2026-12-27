#!/usr/bin/env python
"""Turns the built modules of the dense engine into GLB files that Blender, Windows 3D Viewer or three.js can open. Needs only numpy.
  python cad2/to_glb.py [module ...] [out=models/dense]
Reads cad2/out/<module>.npz (made by cad2/build.sh). Metres, y up, throat at the origin, turbopump at +x: all files share one origin, so they fit together.
One mesh for each kind of part, one node for each place it sits; the node's name says what the piece is."""
import sys, os, json, struct
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
COL = json.load(open(os.path.join(HERE, 'colours.json')))
ROUGH = dict(ground=.25, machined=.35, copper=.4, bronze=.4, rubber=.9, cloth=.95, cable=.7, cable_tan=.8, tape=.8, teflon=.6, boot=.7)
SOFT = {'rubber', 'cloth', 'cable', 'cable_tan', 'tape', 'teflon', 'boot', 'painted_grey', 'painted_white', 'painted_blue', 'red', 'fire_red', 'yellow_paint', 'white_wrap', 'stencil', 'rope', 'ceramic', 'lamp', 'glass'}


def convert(src, dst):
    z = np.load(src); g = json.loads(str(z['meta'])); mats = sorted({q['mat'] for q in g['parts']})
    blob = bytearray(); views = []; acc = []; meshes = []; nodes = []
    def put(a, target):
        while len(blob) % 4: blob.append(0)
        views.append(dict(buffer=0, byteOffset=len(blob), byteLength=a.nbytes, target=target)); blob.extend(a.tobytes()); return len(views) - 1
    for k, q in enumerate(g['parts']):
        v = z[f'v{k}'].astype('<f4'); f = z[f'f{k}'].astype('<u4'); place = z[f'm{k}']
        if not len(f) or not len(place): continue
        small = len(v) < 65535; i = f.reshape(-1).astype('<u2' if small else '<u4')
        acc.append(dict(bufferView=put(v, 34962), componentType=5126, count=len(v), type='VEC3', min=[float(x) for x in v.min(0)], max=[float(x) for x in v.max(0)]))
        acc.append(dict(bufferView=put(i, 34963), componentType=5123 if small else 5125, count=len(i), type='SCALAR'))
        meshes.append(dict(name=q['name'], primitives=[dict(attributes=dict(POSITION=len(acc) - 2), indices=len(acc) - 1, material=mats.index(q['mat']))]))
        for M in place:
            n = dict(name=q['name'], mesh=len(meshes) - 1); M = np.asarray(M, float)
            if np.abs(M - np.eye(4)).max() > 1e-9: M[3] = 0, 0, 0, 1; n['matrix'] = [round(float(x), 7) for x in M.T.reshape(-1)]
            nodes.append(n)
    pieces = len(nodes)
    nodes.append(dict(name=g['name'], children=list(range(pieces)), matrix=[.001, 0, 0, 0, 0, 0, -.001, 0, 0, .001, 0, 0, 0, 0, 0, 1]))   # mm, z up -> m, y up
    J = dict(asset=dict(version='2.0', generator='cad2/to_glb.py', copyright='Machinist, MIT OR Apache-2.0'), scene=0, scenes=[dict(nodes=[pieces])], nodes=nodes, meshes=meshes, accessors=acc, bufferViews=views,
             materials=[dict(name=m, doubleSided=False, pbrMetallicRoughness=dict(baseColorFactor=[round(c ** 2.2, 4) for c in COL.get(m, [.6, .6, .6])] + [1], metallicFactor=0 if m in SOFT else .85, roughnessFactor=ROUGH.get(m, .5))) for m in mats])
    while len(blob) % 4: blob.append(0)
    J['buffers'] = [dict(byteLength=len(blob))]; j = json.dumps(J, separators=(',', ':')).encode(); j += b' ' * (-len(j) % 4)
    with open(dst, 'wb') as o: o.write(struct.pack('<4sII', b'glTF', 2, 28 + len(j) + len(blob)) + struct.pack('<I4s', len(j), b'JSON') + j + struct.pack('<I4s', len(blob), b'BIN\0') + blob)
    return pieces, len({q['name'] for q in g['parts']}), sum(q['tris'] for q in g['parts'])


if __name__ == '__main__':
    out = next((a[4:] for a in sys.argv[1:] if a.startswith('out=')), os.path.join(os.path.dirname(HERE), 'models', 'dense')); src = os.environ.get('CADOUT') or os.path.join(HERE, 'out'); os.makedirs(out, exist_ok=True)
    names = [a for a in sys.argv[1:] if '=' not in a] or sorted(f[:-4] for f in os.listdir(src) if f.endswith('.npz') and '.tmp' not in f); total = 0
    for n in names:
        p, k, t = convert(os.path.join(src, n + '.npz'), os.path.join(out, n + '.glb')); total += p; print(f'{n:10} {p:6,} pieces {k:4} kinds {t:9,} triangles {os.path.getsize(os.path.join(out, n + ".glb")) / 1e6:6.1f} MB')
    print(f'{"together":10} {total:6,} pieces')
