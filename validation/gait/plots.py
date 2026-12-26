import os, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); BLUE, INK, MUTE, SURF = '#2a78d6', '#0b0b0b', '#898781', '#fcfcfb'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#c3c2b7', 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': '#52514e', 'ytick.color': '#52514e', 'figure.facecolor': SURF, 'axes.facecolor': SURF, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.facecolor': SURF})
L = {'knee_deg': 'Knee flexion [deg]', 'ankle_deg': 'Ankle dorsiflexion [deg]', 'knee_Nm_per_kg': 'Knee moment\n(extension +) [Nm/kg]', 'ankle_Nm_per_kg': 'Ankle moment\n(plantarflexion +) [Nm/kg]', 'knee_W_per_kg': 'Knee power [W/kg]', 'ankle_W_per_kg': 'Ankle power [W/kg]', 'grf_v_N_per_kg': 'Vertical ground\nforce [N/kg]', 'grf_ap_N_per_kg': 'Fore-aft ground\nforce [N/kg]'}
def grid(C, cols, rows, fn, title):
    fig, ax = plt.subplots(len(rows), len(cols), figsize=(3 * len(cols), 1.75 * len(rows) + 1), sharex='col', sharey='row', squeeze=False)
    for j, (s, l) in enumerate(cols):
        for i, k in enumerate(rows):
            a = ax[i][j]; a.axhline(0, color='#e1e0d9', lw=.8, zorder=0)
            if (s, l, k) in C:
                x, mu, sd, ok = C[(s, l, k)]; p = np.arange(101) * 1.; p[~ok] = np.nan
                a.fill_between(p, mu - sd, mu + sd, color=MUTE, alpha=.28, lw=0); a.plot(p, mu, color='#52514e', lw=2, ls=(0, (4, 1.6))); a.plot(p, x, color=BLUE, lw=2)
            else: a.text(.5, .5, 'not published', transform=a.transAxes, ha='center', color=MUTE)
            if j == 0: a.set_ylabel(L[k])
            if i == 0: a.set_title(f'{s}\n{l}' + ('' if 'stair' in l else ' m/s'), fontsize=9)
        ax[-1][j].set_xlabel('% of stride' if 'stance' not in l else '% (stance scaled to 60)')
    h = [plt.Line2D([], [], color=BLUE, lw=2), plt.Line2D([], [], color='#52514e', lw=2, ls=(0, (4, 1.6))), plt.Rectangle((0, 0), 1, 1, color=MUTE, alpha=.28, lw=0)]
    fig.suptitle(title, x=.02, ha='left', fontsize=12); fig.legend(h, ['this model', 'measured mean', '±1 SD between people'], loc='upper right', ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .985)); fig.savefig(f'{HERE}/{fn}', dpi=110); plt.close(fig)
def draw(C):
    grid(C, [('Reznick 2021', 'level 0.8'), ('Molinaro 2024', 'level 1.25'), ('Nuckols 2020', 'level 1.25'), ('Molinaro 2024', 'level 1.6')], list(L), 'level_vs_heldout.png', 'Level walking: model against three datasets it never saw')
    grid(C, [('Reznick 2021', 'stair_up 30 deg'), ('Lencioni 2019', 'stair_up stance'), ('Reznick 2021', 'stair_down 30 deg'), ('Lencioni 2019', 'stair_down stance')], ['knee_deg', 'ankle_deg', 'knee_Nm_per_kg', 'ankle_Nm_per_kg', 'grf_v_N_per_kg'], 'stairs_vs_independent.png', 'Stairs: model curves against other laboratories')
    J = json.load(open(f'{HERE}/../../analysis/gait/gait.json'))['cases']; M = np.load(f'{HERE}/data/marsh.npz')
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4)); g = J['level_1.25']; i = np.array([np.where((M['sub'] == s) & (abs(M['v'] - 1.1) < .12))[0] for s in (1, 2, 3)]).ravel()
    for a, k, m, t in zip(ax, ('knee_deg', 'knee_Nm_per_kg', 'knee_W_per_kg'), ('knee', 'mknee', 'pknee'), ('Knee flexion [deg]', 'Knee moment, extension + [Nm/kg]', 'Knee power [W/kg]')):
        a.axhline(0, color='#e1e0d9', lw=.8)
        for n in i: a.plot(range(101), M[m][n], color='#8c8a83', lw=1)
        a.plot(range(101), g[k], color=BLUE, lw=2); a.set_title(t, fontsize=9); a.set_xlabel('% of stride')
    ax[0].legend([plt.Line2D([], [], color=BLUE, lw=2), plt.Line2D([], [], color='#8c8a83', lw=1)], ['model, able-bodied, 1.25 m/s', '3 people, prosthetic knee, 1.0-1.2 m/s'], frameon=False, fontsize=8, loc='upper left'); ax[0].set_ylim(-8, 95)
    fig.suptitle('What people with an above-knee amputation do instead (Marsh 2026)', x=.02, ha='left', fontsize=12); fig.tight_layout(); fig.savefig(f'{HERE}/amputee_knee.png', dpi=110); plt.close(fig)
