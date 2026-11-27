from pathlib import Path
import csv
import math
import numpy as np
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation, LinearTriInterpolator

from fem_experiments import load1, functions1, measure1, exact2, sample2

work = Path(__file__).resolve().parents[1]
data = work / 'results'
figures = work / 'figures'
tables = work / 'tables'

def read(name):
    with (data / name).open(newline='') as stream:
        return list(csv.DictReader(stream))

plt.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Serif'})
def save(fig, name):
    fig.savefig(figures / (name + '.png'), dpi=230)
    fig.savefig(figures / (name + '.pdf'))
    plt.close(fig)

n = 8
x = np.linspace(0, 1, n + 1)
fine = np.linspace(0, 1, 801)
fig, axes = plt.subplots(1, 2, figsize=(6.1, 2.7), layout='constrained')
for ax, case in zip(axes, ('sine', 'power')):
    rhs, _ = load1(case, n)
    ab = np.zeros((3, n - 1))
    ab[0, 1:] = ab[2, :-1] = -n
    ab[1] = 2*n
    values = np.r_[0., solve_banded((1, 1), ab, rhs[1:-1]), 0.]
    exact, _, _ = functions1(case)
    row = next(r for r in read('one_dimensional.csv') if r['case'] == case and int(r['n']) == n)
    for key, value in measure1(case, n, values).items():
        assert math.isclose(value, float(row[key]), rel_tol=1e-11)
    ax.plot(fine, exact(fine), color='#164861', lw=1.7, label='Exact')
    ax.plot(x, values, 'o--', color='#a4441f', ms=3, lw=1.1, label='Computed P1')
    ax.set(title=case.title(), xlabel='x', ylabel='Solution value', xlim=(0,1))
    ax.grid(alpha=.22)
axes[0].legend(loc='lower center', frameon=False, fontsize=8)
axes[1].legend(loc='upper left', frameon=False, fontsize=8)
save(fig,'interval_solutions')

axis = np.linspace(0,1,241)
X,Y = np.meshgrid(axis,axis)
points = np.stack((X,Y),axis=-1)
fig, axes = plt.subplots(2,2, figsize=(6.1,5.5), layout='constrained')
rows = read('two_dimensional.csv')
for axs, case in zip(axes, ('sine', 'power')):
    with np.load(data / f'solution2d_{case}_{n}_d5.npz') as saved:
        xy, tri, values = (saved[k] for k in ('xy','tri','U'))
    mesh = {'tri': tri, 'pts': xy[tri]}
    row = next(r for r in rows if r['case']==case and int(r['n'])==n and int(r['degree'])==5)
    assert math.isclose(sample2(mesh,values,case),float(row['E_sample']),rel_tol=1e-11)
    u = exact2(points,case)
    uh = LinearTriInterpolator(Triangulation(*xy.T,tri),values)(X,Y)
    low = min(float(u.min()), float(uh.min()))
    high = max(float(u.max()), float(uh.max()))
    for ax,z,title in zip(axs,(u,uh),('Exact','Computed P1')):
        img = ax.pcolormesh(X,Y,z,cmap='viridis',vmin=low,vmax=high,shading='auto',rasterized=True)
        ax.set(title=f'{case.title()} — {title}', xlabel='x', ylabel='y', aspect='equal',
               xticks=[0,.5,1], yticks=[0,.5,1], xlim=(0,1), ylim=(0,1))
    fig.colorbar(img,ax=list(axs),shrink=.85,pad=.035)
save(fig,'square_solutions')

scaling = []
for row in rows:
    if row['case'] == 'sine' and int(row['degree']) == 5:
        h = float(row['h'])
        error = float(row['E_sample'])
        scaling.append((int(row['n']), error, error / h**2, error / (h**2 * abs(math.log(h)))))
header = r"""\begin{table}[htbp]
\centering\small
\begingroup
\renewcommand{\thetable}{3a}
\renewcommand{\theHtable}{sine-scaling}
\addtocounter{table}{-1}
\caption[Normalized sampled maximum errors for the sine solution]{Normalized sampled maximum errors for the sine solution on the square.}
\label{tab:sine-scaling}
\begin{tabular}{@{}rrrr@{}}
\toprule
$n$ & $S_{16}$ & $S_{16}/h^2$ & $S_{16}/(h^2|\log h|)$ \\
\midrule
"""
footer = r"""\bottomrule
\end{tabular}
\endgroup
\end{table}
"""
body = ''.join(f'{n} & {error:.7f} & {power:.6f} & {log_power:.6f} ' + r'\\' + '\n'
               for n, error, power, log_power in scaling)
assert [row[0] for row in scaling] == [8, 16, 32, 64]
(tables / 'sine_scaling.tex').write_text(header + body + footer, encoding='utf-8')
