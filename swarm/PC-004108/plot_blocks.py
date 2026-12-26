#!/usr/bin/env python3
"""Draw NPT block diagnostics as SVG from saved cell and site means."""
import argparse
import json
import math
from pathlib import Path
from xml.sax.saxutils import escape
import numpy as np
from structure import log_shape_change, steinhardt

HERE = Path(__file__).resolve().parent
INK, LABEL, GRID = '#152b42', '#3a526b', '#d6e1e8'
COLORS = ['#086d7b', '#2953a3', '#a8481b']


def stats(record):
    # Each point is a block mean geometry. Nonlinear properties of those
    # geometries are different from time averages of instantaneous properties.
    arr = []
    for b in record['cell_blocks']:
        h = np.asarray(b['cell'])
        x = b['frac'] @ h
        d = (np.sqrt(2.) * np.linalg.det(h)/len(x))**(1/3)
        _, q4, _ = steinhardt(h, x, 1.2*d)
        arr.append([100*log_shape_change(record['input_cell'], h), q4])
    return np.array(arr).T


def svg(records):
    data = [(k, stats(d)) for k, d in records]
    all_rows = np.hstack([s for _, s in data])
    repeat = data[3][1] if len(data) == 4 else None
    violet = '#87488b'
    ymax = [max(20, 5*math.ceil(all_rows[0].max()/5)),
            max(.23, .05*math.ceil(all_rows[1].max()/.05))]
    w, height = 1160, 594
    text = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 594" width="1160" height="594" role="img" aria-labelledby="title desc">',
            '<title id="title">Cell shape and bond order over the 50 K NPT production window</title>',
            '<desc id="desc">Columns show three search starts. Dashes with squares show an independent repeat of q_r5. Top panels give deviatoric log stretch from the input. Lower panels give Q4 on each mean geometry. The vertical lines separate production halves.</desc>',
            '<rect width="100%" height="100%" fill="#fff"/>',
            '<g font-family="DejaVu Sans, Arial, sans-serif">']

    def label(x,y,value,size=16,weight=400,align='start',color=INK):
        text.append(f'<text x="{x:g}" y="{y:g}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{align}">{escape(str(value))}</text>')

    def line(x1,y1,x2,y2,stroke=GRID,width=1,dash=''):
        extra = f' stroke-dasharray="{dash}"' if dash else ''
        text.append(f'<line x1="{x1:g}" y1="{y1:g}" x2="{x2:g}" y2="{y2:g}" stroke="{stroke}" stroke-width="{width}"{extra}/>')

    label(25, 34, 'Cell shape and local bond order during sampling', 24, 700)
    label(w-26, 32, '50 K   /   8 beads   /   zero external pressure', 16, 400, 'end', LABEL)
    line(25,52,w-25,52)
    label(22,157,'Shape',17,700)
    label(22,180,'100 S',16,400,'start',LABEL)
    label(22,362,'Order',17,700)
    label(22,385,'Q₄',17,400,'start',LABEL)
    for col, (name, s) in enumerate(data[:3]):
        left=149+col*325
        right=left+295
        n=s.shape[1]
        x=np.linspace(left, right, n)
        color=COLORS[col]
        if col==0 and repeat is not None:
            line(left+22,78,left+56,78,color,2.7)
            label(left+63,84,name,18,700,'start',color)
            line(left+151,78,left+185,78,violet,2.5,'6,4')
            label(left+192,84,'repeat',18,700,'start',violet)
        else:
            label(.5*(left+right),84,name,19,700,'middle',color)
        for row, top in enumerate([104,319]):
            bottom=top+150
            def ypos(v):
                return bottom-(bottom-top)*v/ymax[row]
            ticks = [0,ymax[0]/2,ymax[0]] if row == 0 else [0,.10,.20]
            for v in ticks:
                y=ypos(v)
                line(left,y,right,y)
                if col==0:
                    label(left-12,y+5,f'{v:g}' if row==0 else f'{v:.2f}',14,400,'end',LABEL)
            line(.5*(left+right),top,.5*(left+right),bottom,'#9cabb9',1.2,'3,4')
            if row==1:
                for v, ref in [(.190941,'FCC'),(.097222,'HCP')]:
                    line(left,ypos(v),right,ypos(v),'#687d90',1.3,'7,5')
                    if col==2:
                        label(right+9,ypos(v)+5,ref,14,700,'start',LABEL)
            y=ypos(s[row])
            pts=' '.join(f'{a:.2f},{b:.2f}' for a,b in zip(x,y))
            text.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.7" stroke-linejoin="round" points="{pts}"/>')
            for a,b in zip(x,y):
                text.append(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="3.0" fill="{color}"/>')
            if col==0 and repeat is not None:
                y2 = ypos(repeat[row])
                pts2 = ' '.join(f'{a:.2f},{b:.2f}' for a,b in zip(x,y2))
                text.append(f'<polyline fill="none" stroke="{violet}" stroke-width="2.3" stroke-dasharray="6,4" points="{pts2}"/>')
                for a,b in zip(x,y2):
                    text.append(f'<rect x="{a-2.5:.2f}" y="{b-2.5:.2f}" width="5" height="5" fill="{violet}"/>')
            if row==1:
                for i in [1,5,10,15,20]:
                    label(x[i-1],bottom+24,i,14,400,'middle',LABEL)
    label(w/2,522,'NPT production block',17,700,'middle')
    line(25,536,w-25,536)
    label(25,558,'Each point uses one 70-sweep mean geometry. Vertical lines divide production halves.',15,400,'start',LABEL)
    label(25,580,'Shape excludes volume change. The horizontal guides show ideal FCC and HCP values of Q₄.',15,400,'start',LABEL)
    text.extend(['</g>','</svg>'])
    return '\n'.join(text)+'\n'


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory', type=Path, default=HERE/'runs')
    p.add_argument('--output', type=Path, default=HERE/'relaxation.svg')
    p.add_argument('--check', action='store_true')

    args = p.parse_args()
    rows = []
    for name in ['q_r5','q_r0','st_r0','repeat_q_r5']:
        d = json.loads((args.directory/f'{name}.json').read_text())
        if (d['T'],d['P'],d['P_GPa'],d['npt_prod'],len(d['cell_blocks'])) != (50,8,0,1400,20):
            raise ValueError('unexpected plotting conditions')
        rows.append((name,d))
    graphic = svg(rows)
    if args.check:
        if args.output.read_text() != graphic:
            raise ValueError('different SVG')
        print('Block plot verified')
    else:
        args.output.write_text(graphic)
