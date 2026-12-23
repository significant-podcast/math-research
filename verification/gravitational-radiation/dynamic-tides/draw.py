"""Contiguous segments of the computed response for the self-contained TeX figure.
The call python draw.py produces figure.tex. The manuscript already embeds it.
"""
from pathlib import Path
from response import evaluate, mp
mp.mp.dps=31
out=[]
def panel(lo,hi,bottom,top,ticks,ys,poles,zeros,xlabel,height):
    width=14.6
    x=lambda s: width*(s-lo)/(hi-lo)
    y=lambda s: height*(s-bottom)/(top-bottom)
    out.append(r'\begin{tikzpicture}[font=\footnotesize]')
    out.append(r'\fill[pale!52] (0,0) rectangle (%.3f,%.3f);'%(width,height))
    for t in ys:
        out.append(r'\draw[%s] (0,%.3f) -- (%.3f,%.3f);'%('ink!55' if t==0 else 'ink!14',y(t),width,y(t)))
        out.append(r'\node[anchor=east,text=ink] at (0,%.3f) {$%g$};'%(y(t),t))
    for t,name in ticks:
        out.append(r'\node[anchor=north,text=ink] at (%.4f,0) {$%s$};'%(x(t),name))
    for k,omega in poles:
        out.append(r'\draw[rust,dashed] (%.5f,0) -- (%.5f,%.3f);'%(x(omega),x(omega),height))
        out.append(r'\node[anchor=north west,text=rust] at (%.5f,%.3f) {$\Omega_%d$};'%(x(omega),height,k))
    out.append(r'\begin{scope}\clip (0,0) rectangle (%.3f,%.3f);'%(width,height))
    edges=[lo]+[i[1] for i in poles]+[hi]
    for a,b in zip(edges,edges[1:]):
        vals=[]
        for j in range(145):
            w=a+(b-a)*(1-mp.cos(mp.pi*j/144))/2
            if w==a and a!=lo or w==b and b!=hi: continue
            v=float(evaluate(1j*w,55)[0].real)
            vals.append('(%.4f,%.4f)'%(x(float(w)),max(-10,min(12,y(v)))))
        out.append(r'\draw[teal,line width=1.0pt] plot coordinates {'+'\n'.join(' '.join(vals[i:i+5]) for i in range(0,len(vals),5))+'};')
    out.append(r'\end{scope}')
    for w in zeros:
        out.append(r'\fill[ink] (%.5f,%.5f) circle(1.55pt);'%(x(w),y(0)))
    out.append(r'\node[text=ink] at (%.4f,-.71) {%s};'%(width/2,xlabel))
    out.append(r'\end{tikzpicture}\par')
panel(0,2.25,-1.2,1.2,[(i/4,'%g'%(i/4)) for i in range(10)],[-1,-.5,0,.5,1],[(1,.9349645953960064),(2,1.756203320063)], [1.7172634976459],r'$\omega R$',4.3)
panel(2.99696,2.99704,-.10,.10,[(2.997+i*1e-6,str(i)) for i in range(-40,41,10)],[-.08,-.04,0,.04,.08],[(3,2.99700229341942)], [2.99698792848848],r'$10^6(\omega R-2.997)$',3.8)
Path('figure.tex').write_text('\n'.join(out)+'\n')
