"""Figure for R = 1,000 m: same layout as fig05 (R = 1,500 m). Style block copied from figures.py (everything before '# ---- data')."""
src = open('figures.py').read().split('# ---- data')[0]
exec(src)
iv = pd.read_csv('iv1000_ri_summary.csv'); dr = pd.read_csv('iv1000_ri_draws.csv'); co = pd.read_csv('iv1000_contamination.csv').set_index('lines').share_treated
m35 = iv[iv.ri == 'shift 3-5 km (main)'].set_index('zone')
fig, axs = plt.subplots(1, 3, figsize=(11, 3.4), gridspec_kw={'width_ratios': [1.1, 1, 1]})
for i, (z, lab) in enumerate((('all', 'Whole city'), ('inner', 'Centre (< 11 km)'), ('outer', 'Periphery (≥ 11 km)'))):
    r = m35.loc[z]
    axs[0].errorbar(r.rf, -i + 0.15, xerr=1.96 * r.rf_se, fmt='o', color=MUTED, ms=4.5, lw=1.2, label='Reduced form' if i == 0 else None)
    axs[0].errorbar(r.wald, -i - 0.15, xerr=1.96 * r.wald_se, fmt='o', color=BLUE, ms=5, lw=1.4, label='IV (Wald-DiD)' if i == 0 else None)
axs[0].set_yticks([0, -1, -2]); axs[0].set_yticklabels([f'{n}\n(first stage {m35.loc[z].fs:.2f})' for z, n in (('all', 'Whole city'), ('inner', 'Centre (< 11 km)'), ('outer', 'Periphery (≥ 11 km)'))], fontsize=8); axs[0].axvline(0, color=AXIS, lw=1)
axs[0].grid(axis='y', visible=False); axs[0].set_xlabel('Effect (%)'); axs[0].set_title('a. IV estimates'); axs[0].legend(loc='lower left', bbox_to_anchor=(0, 1.08), ncol=2)
for ax, (lab, ttl) in zip(axs[1:], (('shift 3-5 km (main)', 'b. Lines shifted 3-5 km'), ('shift 1.5-3 km', 'c. Lines shifted 1.5-3 km'))):
    a = dr[(dr.ri == lab) & (dr.zone == 'all')].rf; act = iv[(iv.ri == lab) & (iv.zone == 'all')].iloc[0]
    ax.hist(a, bins=24, color='#9ec5f4', edgecolor='white', lw=0.6); ax.axvline(act.rf, color=ORANGE, lw=2)
    ax.text(act.rf - 0.1, ax.get_ylim()[1] * 0.97, f'actual {act.rf:+.1f}\np = {act.ri_p:.3f}', color=INK, fontsize=7.5, va='top', ha='right')
    ax.set_title(ttl); ax.set_xlabel('Reduced form with placebo lines (%)'); ax.set_ylabel('Draws' if ax is axs[1] else '')
note(fig, f'Outcome: firms present before each opening, R = 1,000 m. Panels b-c: 200 draws in which every straight segment is shifted '
          f'perpendicularly by a random distance (whole city); {co["1.5-3km"]*100:.0f}% of cells on 1.5-3 km placebo lines actually received a station ({co["real"]*100:.0f}% on real lines).', y=-0.05)
save(fig, 'fig05_iv_randomisation_inference_R1000')
