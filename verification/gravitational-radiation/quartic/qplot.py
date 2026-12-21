"""Write the two near-optimal envelopes to a small TikZ figure, for display only."""
from pathlib import Path

def pulses(x):
    r=(1-x*x)**3
    u=(9*x*x-1)/8
    v=x*(11*x*x-3)/8
    g=r*(1-6*x/25+u/17-v/80)
    return g,-r*(x-9*u/26+v/12)-0.15545923475*g

out=[r'\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\small]',
     r'\draw[muted!55] (0,0)--(13.2,0);']
for i in range(5):
    out.append(rf'\draw[muted!30] ({3.3*i:.1f},-1.12)--({3.3*i:.1f},1.12);')
    out.append(rf'\node[below,muted] at ({3.3*i:.1f},-1.12) {{{1+.25*i:g}}};')
for j,col in enumerate(['sea','copper']):
    vals=[pulses(k/100-1)[j] for k in range(201)]
    m=max(map(abs,vals))
    coords=' '.join('({:.4f},{:.5f})'.format(k*.066,1.05*a/m) for k,a in enumerate(vals))
    out.append(r'\draw['+col+',line width=1.3pt] plot coordinates {'+coords+'};')
out.extend([r'\node[sea] at (8.95,1.06) {earlier $g$};',
            r'\node[copper] at (10.95,-.89) {later $h$};',
            r'\end{tikzpicture}'])
Path('pulse-plot.tex').write_text('\n'.join(out)+'\n')

