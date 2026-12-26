"""Rebuild the three-panel diagram and the ten test graphs in the guide."""
from math import pi, cos, sin
import json
import sys
from surfaces import heawood
from verify import graph_list


def polygon(n,r,phi=-pi/2):
    return [(r*cos(phi+2*pi*i/n),r*sin(phi+2*pi*i/n)) for i in range(n)]


def diagram():
    s = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1110 380" role="img" aria-labelledby="title">',
         '<title id="title">Cube, expanded tetrahedron and Heawood graph: three different tests</title>',
         '<rect width="1110" height="380" fill="#f5f7f7" rx="12"/>',
         '<g font-family="DejaVu Sans, sans-serif" text-anchor="middle" fill="#18364b">']
    tests = graph_list()
    def panel(c, pos, edges, title, sub, desc, highlight=()):
        s.append(f'<g transform="translate({c} 0)">')
        s.append(f'<text y="38" font-size="21" font-weight="bold">{title}</text>')
        s.append(f'<text y="66" font-size="16" fill="#00736e">{sub}</text>')
        s.append('<g transform="translate(0 196)">')
        for a,b in edges:
            x,y=pos[a];u,v=pos[b]
            s.append(f'<path d="M{x:.2f},{y:.2f} L{u:.2f},{v:.2f}" stroke="#426279" stroke-width="2.3"/>')
        for i,(x,y) in enumerate(pos):
            color = '#b64227' if i in highlight else '#00736e'
            s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="8.4" fill="{color}" stroke="white" stroke-width="2"/>')
        s.append('</g>')
        s.append(f'<text y="354" font-size="16">{desc}</text></g>')
    for x in (370,740):
        s.append(f'<path d="M{x},24 V356" stroke="#cad6d9"/>')
    panel(185,[p for pair in zip(polygon(4,127,pi/4),polygon(4,60,pi/4)) for p in pair],
          tests['P4'],'Cube','8 vertices · 12 edges','One test in the definite case')
    tri=polygon(3,145)
    pos=[(0,12)]
    for i in range(3):
        x,y=tri[i]
        for j in [(0,0),tri[(i+1)%3],tri[(i-1)%3]]:
            pos.append((.745*x+.255*j[0],12+.745*y+.255*j[1]))
    red={0,2,5,8}
    assert not any(i in red and j in red for i,j in tests['H'])
    assert all(sum((i==v and j in red) or (j==v and i in red) for i,j in tests['H'])==2
               for v in set(range(10))-red)
    panel(555,pos,tests['H'],'Three expanded vertices','10 vertices · 15 edges','One of two surviving assignments',red)
    panel(925,polygon(7,114)+polygon(7,65,-pi/2-0.14),heawood()[0],
          'Heawood graph','14 vertices · 21 edges','No witness on the sphere',range(7))
    return '\n'.join(s+['</g></svg>'])


if __name__ == '__main__':
    if sys.argv[1:] == ['--edges']:
        print(json.dumps(graph_list(),separators=(',',':')))
    else:
        print(diagram())
