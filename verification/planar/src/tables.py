"""Assemble summary tables for the planar tests note, using completed files only."""
from pathlib import Path
import numpy as np,os,math
from response_stats import process
os.chdir(Path(__file__).resolve().parent)
def rows(name):
    with open(name+'_stats.txt') as f:
        labels=next(f).split()
        return [dict(zip(labels,map(float,line.split()))) for line in f if line.strip()]
def table(spec,title,body):
    return '\n'.join([r'\begin{center}\small',r'\begin{tabular}{'+spec+r'}\toprule',title+r'\\\midrule',*(row+r'\\' for row in body),r'\bottomrule\end{tabular}\end{center}'])
def response():
    numbers,brackets=process()
    out=[]
    for r,w,N,est,lo,hi in brackets:
        estimates=[f'{v:.3f}' for i,j,wp,p,n,v,se,rad in numbers if (i,j)==(r,w) and wp in (.03125,.0625,.125)]
        fmt=lambda x:f'{x:g}'
        if len(estimates)!=3:raise ValueError((r,w,len(estimates)))
        out.append(' & '.join([str(r),str(w),f'{N:,}',*estimates,f'{est:.3f}' if np.isfinite(est) else '--',f'$[{fmt(lo)}, {fmt(hi)}]$']))
    return table('rrrrrrrc',r'$R$ & $w$ & Trials & $1/32$ & $1/16$ & $1/8$ & Interp. & Joint bracket',out)
def sector():
    out=[]
    for row in rows('sector'):
        r,w,n=[int(row[f]) for f in ('r','window','n')]
        if r%2:continue
        out.append(' & '.join([str(r),str(w),f'{n:,}',*[f'{row[x]:.3f}' for x in ('medianGap','medc','swap','facet','reverse','m.5')]]))
    return table('rrrrrrrrr',r'$R$ & $w$ & Trials & Gap & Scale & Flip & Midpoint & Both & Short',out)

def family():
    data={}
    for i,name in enumerate(('graph','oblique','rays','quant')):
        for row in rows(name):
            r,w=map(int,list(row.values())[:2]);c=row['c']
            if r%2 or row.get('gap_cap',.8)!=.8:continue
            data[(r,w,c,i)]=int(row.get('n',row.get('samples'))),row['harmonic'],row['se_harmonic']
    out=[]
    for r,w in sorted(set(k[:2] for k in data)):
        items=[]
        for c in (.25,.5,1.):
            cells=[data.get((r,w,c,i)) for i in range(4)]
            if not all(cells) or min(v[0] for v in cells)<500:continue
            N=min(v[0] for v in cells);se=max(v[2] for v in cells)
            items.append(' & '.join([str(r),str(w),str(c),*[f'{row[1]:.3f}' for row in cells],f'{N:,}',f'{se:.3f}']))
        if items:out.extend(items)
    return table('rrrrrrrrr',r'$R$ & $w$ & $c$ & Normal & Oblique & Shift & Quantile & $N_{\min}$ & SE$_{\max}$',out)
def dual():
    out=[]
    for r in rows('dual'):
        u=math.ceil(1000*r['upper'])/1000
        l=math.floor(1000*r['lower'])/1000
        out.append(' & '.join([str(int(r['r'])),f"{int(r['n']):,}",f"{r['normal']:.3f}",f"{u:.3f}",f"{r['quantile']:.3f}",f"{l:.3f}"]))
    return table('rrrrrr',r'$R$ & Trials & Normal support & Upper & Quantile & Lower',out)

def generate():
    path=Path('EA_reflection_tests.tex')
    s=path.read_text().split('% begin tables')[0]
    s+='% begin tables\n'+r'''\section{Finite squares}

\subsection{Two sector optima}
Gap is the median half-gap $g$. Scale is the median of $2g\sqrt{w/|D|}$. Flip records a change of the winning probe sign, Midpoint the test at $t=1$, and Both the retention of both sector words at $t=2$. Short intersects Both with $2g\sqrt{w/|D|}\le1/2$.
'''+sector()+r'''

\subsection{The first harmonic mass}
We use $G=0.8$. Shift uses excess height, Quantile uses the optimal mass in \eqref{e:end}. Each row gives the smallest trial count and largest estimated standard error among the four estimates. We require at least 500 completed samples for each column and include only even ambient sides. Some runs use a time budget with completed batches. These standard errors are descriptive. The data archive reports all completed settings separately.
'''+family()+r'''

\subsection{Can reweighting the ordinary reflections suffice?}

For a full square take $c=3/4$. Define $V_{\rm mid}$ by the quadratic covering problem in \cite{harmonic} restricted to all separating normal reflections whose midpoint belongs to $K$. There is no height cap on this family. Write $U$ for the indicator of at least one such move of cost at most $c/\sqrt R$. The covering function $U$ is feasible since each used edge is reversible, so
\[
 V_{\rm mid}\le\E U .
\]
It suffices to enumerate minimal cuts. Indeed a nonminimal cut decomposes into nonempty disjoint cuts. If its midpoint belongs to $K$, the sum on each component vanishes there, an extra linear constraint on the original continuous input. A minimal cut is a simple cycle of the planar dual, allowing two-edge cycles. It has at most $(R-1)^2+1$ edges, including the possibility of visiting the exterior vertex. Thus a complete search needs only half-gaps
\[
 g\le \frac38\sqrt{((R-1)^2+1)/R}.
\]

On the same independent disorders and probe pairs we estimate the first harmonic mass of the quantile family at $G=0.8$, including its oblique choices. This is a lower bound for the covering value on that family. Each observation in each column lies in $[0,1]$. The two one-sided confidence bounds use $\sqrt{\log(8/0.05)/(2N)}$ and outward rounding. They have a joint sampling guarantee of at least $95\%$ over four prespecified sizes $6,8,10,12$ in this experiment. We report only completed batches. A row with Upper below $1/2$ and Lower above $1/2$ separates the two tests even after optimizing the midpoint weights. This describes one finite radius. The last columns do not bound the original response at that radius.

'''+dual()+r'''

\subsection{Direct Gaussian perturbation}
The three central columns estimate $C(p)$ at the displayed values of $wp$. The last columns give the interpolated value and a simultaneous bracket for $wp_{1/2}$. We use completed, fixed-size runs only.
'''+response()+r'''

\paragraph{Interpretation.}
The unrestricted sign flip and the retention of both sector optimizers have very different probabilities. Reversibility is a real restriction in the two-sector test. Full squares and their interior windows also differ. In particular the ambient side must be recorded in addition to the probe scale. The decreasing interpolated values in the small squares motivate the displacement scale, but the double limit in the transport criterion is not tested by taking a few values of $c$ on bounded squares. No limiting exponent is fitted.

\begin{thebibliography}{9}
\bibitem{harmonic} EA project. \texttt{EA\_harmonic.tex}, Section~3 and the criterion of Section~2.
\end{thebibliography}
\end{document}
'''
    path.write_text(s)
if __name__=='__main__':generate()
