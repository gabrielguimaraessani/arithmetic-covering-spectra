"""Generate PDF and PNG versions of the three publication figures."""
from mpmath import mp
from phase_law import Edge, counts, early, exact_asymptotic, rules, weights
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

ink = '#142E45'
dark = '#3D5265'
grid = '#DCE6EA'
colors = ['#136699', '#049685', '#B0630A', '#9A3962']
mpl.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 11,
    'xtick.color': dark,
    'ytick.color': dark,
    'text.color': ink,
    'axes.labelcolor': dark,
    'axes.spines.right': False,
    'axes.spines.top': False,
    'axes.spines.left': False,
    'axes.edgecolor': '#C4D4DC',
    'xtick.major.size': 0,
    'ytick.major.size': 0,
    'xtick.major.pad': 7,
    'ytick.major.pad': 6,
    'axes.axisbelow': True,
    'pdf.fonttype': 42,
    'figure.facecolor': 'white',
})


def base(a):
    a.grid(axis='y', color=grid, lw=0.8)


def save(f, name):
    f.savefig(name + '.png', dpi=185, facecolor='white')
    f.savefig(name + '.pdf', facecolor='white')
    plt.close(f)


def label(f, x, y, s, size=11, c=dark, weight='normal'):
    f.text(x, y, s, fontsize=size, color=c, weight=weight, ha='left', va='center')


def edgeplot():
    M = Edge(338)
    f = plt.figure(figsize=(11, 6.1))
    label(f, 0.06, 0.936, 'Same two upper bands, different probabilities', 21, ink, 'bold')
    label(f, 0.06, 0.87, 'm = 338     /     Distance from the maximum increases to the right. Each area gives a probability in parts per million.', 10.8)
    for k, (w, c) in enumerate(zip(rules, colors)):
        x = 0.06 + 0.227 * k
        label(f, x, 0.781, w + '    ' + f'{float(M.mass(w) * 1e6):.5f}' + ' ppm', 12, c, 'bold')
    a = f.add_axes([0.073, 0.235, 0.553, 0.4])
    b = f.add_axes([0.736, 0.235, 0.225, 0.4])
    for ax in (a, b):
        base(ax)
    label(f, 0.073, 0.692, 'A    Band closest to the maximum', 12, ink, 'bold')
    label(f, 0.736, 0.692, 'B    Second band', 12, ink, 'bold')
    for k, ax in enumerate([a, b]):
        lo, hi, rows = M.bands[k]
        cuts = sorted(set((float(v) for line in rows for v in line[:2])))
        for l, r in zip(cuts, cuts[1:]):
            mid = (l + r) / 2
            xx = np.linspace(l, r, 100)
            for w, c in zip(rules, colors):
                vals = np.zeros_like(xx)
                for z0, z1, i, j, h in rows:
                    if not float(z0) < mid < float(z1):
                        continue
                    u = j * (xx - float(z0)) / (M.P - xx)
                    phase = sum(
                        float(t) * np.maximum(0, np.minimum(sig, u) - np.maximum(0, u - 1)) / sig
                        for sig, t in weights(338, i, w)
                    )
                    vals += phase / (M.P - xx) / float(M.norm) * 1e6
                if k == 0 or w == '248':
                    col = c if k == 0 else ink
                    ax.plot(xx, vals, lw=2.25, color=col)
                    ax.fill_between(xx, 0, vals, alpha=0.045 if k == 0 else 0.11, color=col)
                    if r in [float(o[1]) for o in rows]:
                        y1 = float(M.density(w, mp.mpf(r) + mp.mpf('1e-12'))) * 1e6
                        ax.plot([r, r], [vals[-1], y1], lw=1.2, ls=':', color=col, alpha=0.9)
        ax.set_ylim(bottom=0)
    a.set_xlim(0, 1.01)
    a.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    a.set_ylabel('Density  (ppm per unit of z)', fontsize=10.3)
    b.set_xlim(1.143, 1.174)
    b.set_ylim(0, 0.45)
    b.set_xticks([1.145, 1.155, 1.165])
    b.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    b.text(0.04, 0.91, 'All rules coincide', transform=b.transAxes, fontsize=10.5, fontweight='bold', color=ink)
    b.text(0.04, 0.8, f"{float(M.mass('248', 1) * 1e6):.5f} ppm", transform=b.transAxes, fontsize=11)
    label(f, 0.073, 0.121, 'Distance from the maximum    z = P (1 − A/U)', 11, ink, 'bold')
    label(f, 0.073, 0.058, 'The panels use different scales. The gap between them has zero mass. Dotted lines mark jumps in the density.', 10)
    save(f, 'Farey-Weighted-338')


def residues():
    f = plt.figure(figsize=(11, 5.9))
    label(f, 0.06, 0.93, 'Upper-band mass has a 32-class pattern', 20, ink, 'bold')
    label(f, 0.06, 0.857, 'The limiting coefficient depends on both the residue of m and the step rule. The top row counts upper bands.', 10.9)
    a = f.add_axes([0.079, 0.205, 0.884, 0.455])
    base(a)
    r = np.arange(32)
    h = np.array([float(exact_asymptotic(int(u), '214')) for u in r])
    l = np.array([float(exact_asymptotic(int(u), '248')) for u in r])
    for i in [1, 5]:
        a.axvspan(i - 0.44, i + 0.44, color='#FAEBC4', alpha=0.84)
    a.vlines(r, l, h, color='#B4C9D7', lw=2)
    a.scatter(r, h, s=32, c=colors[0], zorder=4)
    a.scatter(r, l, s=34, c=colors[-1], zorder=4, marker='D')
    for i in r:
        t = counts[(i * i + 8 * i + 18) % 64]
        a.text(i, 1.086, str(t), transform=a.get_xaxis_transform(), va='center', ha='center', fontsize=11, color=ink if i not in [1, 5] else '#904700', fontweight='bold')
    a.set_ylim(0, 2)
    a.set_xlim(-0.65, 31.65)
    a.set_xticks(r)
    a.set_yticks([0, 0.5, 1, 1.5, 2])
    a.tick_params(axis='x', labelsize=9.6)
    a.set_ylabel('Limiting coefficient', fontsize=11)
    label(f, 0.06, 0.769, 'Upper bands', 10.5, ink, 'bold')
    label(f, 0.078, 0.088, 'm mod 32', 11, ink, 'bold')
    label(f, 0.235, 0.088, '●  214', 12, colors[0], 'bold')
    label(f, 0.329, 0.088, '◆  248', 12, colors[-1], 'bold')
    ratio = float(exact_asymptotic(5, "248") / exact_asymptotic(1, "248"))
    label(f, 0.436, 0.088, f'Two bands in classes 1 and 5, yet a {ratio:.2f}× ratio under 248.', 10.7, ink)
    save(f, 'Farey-Weighted-Period')


def earlyplot():
    f = plt.figure(figsize=(10.8, 4.7))
    label(f, 0.06, 0.9, 'Crossing the plateau at a fixed scale', 19, ink, 'bold')
    label(f, 0.06, 0.805, 'Conditional probability of strict excess at τ = 107, averaged over states and both phases', 11)
    for q, m in enumerate([337, 338]):
        ax = f.add_axes([0.094 + q * 0.47, 0.136, 0.356, 0.488])
        v = [float(early(m, 107, w)) * 100 for w in rules]
        label(f, 0.094 + q * 0.47, 0.69, 'm = ' + str(m), 12, ink, 'bold')
        ax.barh(range(4), v, color=colors, height=0.57)
        for i, n in enumerate(v):
            ax.text(n + 1.5, i, f'{n:.2f}%', va='center', fontsize=11, color=ink, weight='bold')
        ax.set_xlim(0, 83)
        ax.set_yticks(range(4), rules)
        ax.set_xticks([0, 20, 40, 60, 80], ['0', '20', '40', '60', '80%'])
        ax.grid(axis='x', color=grid)
        ax.invert_yaxis()
    save(f, 'Farey-Weighted-Phase')


if __name__ == '__main__':
    edgeplot()
    residues()
    earlyplot()
