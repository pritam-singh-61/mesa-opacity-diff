"""The figures made for every composition."""

import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.ticker import FormatStrFormatter
from scipy.stats import gaussian_kde

DPI = 200
REF = dict(color='0.45', ls=':', lw=1)   # zero line in difference plots
R_SLICES = [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1]
T_SLICES = [2.9, 3.0, 3.1, 3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2]
COLORS = ['#E69F00', '#0072B2', '0.25', '#009E73', '#CC79A7']


def extent(ct, cr):
	"""imshow extent for cell centres ct (log T) and cr (log R)."""
	dt = (ct[1] - ct[0]) / 2
	dr = (cr[1] - cr[0]) / 2
	return [cr[0] - dr, cr[-1] + dr, ct[0] - dt, ct[-1] + dt]


def heatmap(data, ct, cr, cmap, title, clabel, fname, zero_line=True, uneven=False):
	"""Map of a difference over log R and log T, centred on zero."""
	plt.figure(figsize=(8, 6.4))
	lo, hi = np.nanmin(data), np.nanmax(data)
	if uneven and lo < 0 < hi:
		norm = TwoSlopeNorm(vmin=lo, vcenter=0, vmax=hi)      # each side to its own extreme
	else:
		lim = max(abs(lo), abs(hi), 1e-12)
		norm = Normalize(vmin=-lim, vmax=lim)
	im = plt.imshow(data, origin='lower', aspect='auto', cmap=cmap, norm=norm, extent=extent(ct, cr))
	if zero_line and lo < 0 < hi:
		plt.contour(cr, ct, data, levels=[0], colors='black', linewidths=0.5, alpha=0.3)
	plt.title(title, fontsize=13)
	plt.xlabel(r'$\log R$', fontsize=12)
	plt.ylabel(r'$\log T$', fontsize=12)
	cb = plt.colorbar(im)
	if isinstance(norm, TwoSlopeNorm):
		# rounded toward zero so that the ticks stay inside the range
		cb.set_ticks(np.trunc(100 * np.r_[np.linspace(lo, 0, 5), np.linspace(0, hi, 6)[1:]]) / 100)
	cb.ax.yaxis.set_major_formatter(FormatStrFormatter('%.3g'))
	cb.set_label(clabel, fontsize=12)
	plt.savefig(fname, dpi=DPI, bbox_inches='tight')
	plt.close()


def slices(labels, k, ct, cr, tag, folder):
	"""log kappa of every table along log T at fixed log R and along log R at fixed log T."""
	for along, targets, grid in (('T', R_SLICES, cr), ('R', T_SLICES, ct)):
		sub = os.path.join(folder, f'slices_fixed_{"R" if along == "T" else "T"}')
		os.makedirs(sub, exist_ok=True)
		for target in targets:
			j = int(np.argmin(np.abs(grid - target)))
			plt.figure(figsize=(8, 5))
			for n, (lab, kk) in enumerate(zip(labels, k)):
				x, y = (ct, kk[:, j]) if along == 'T' else (cr, kk[j, :])
				plt.plot(x, y, color=COLORS[n % len(COLORS)], label=lab, lw=1.5)
			fixed = 'R' if along == 'T' else 'T'
			plt.xlabel(rf'$\log {along}$', fontsize=12)
			plt.ylabel(r'$\log \kappa$', fontsize=12)
			plt.title(rf'$\log {fixed} = {target}$ ({tag})', fontsize=12)
			plt.legend(frameon=False)
			plt.savefig(os.path.join(sub, f'{fixed}{target}.png'), dpi=DPI, bbox_inches='tight')
			plt.close()


def pair(la, lb, ka, kb, ct, cr, tag, folder):
	"""All figures for one pair of tables: maps of the difference and of the relative
	difference, the distribution of the differences, the difference along log T and log R,
	and the derivatives of the difference."""
	os.makedirs(folder, exist_ok=True)
	diff = ka - kb
	rel = 10 ** diff - 1
	dlabel = rf'$\log \kappa_{{\rm {la}}} - \log \kappa_{{\rm {lb}}}$'
	heatmap(diff, ct, cr, 'RdBu_r', rf'$\Delta \log \kappa$, {tag}', dlabel,
			os.path.join(folder, 'dlogk_map.png'))
	heatmap(rel, ct, cr, 'RdBu_r', f'Relative difference, {tag}',
			rf'$(\kappa_{{\rm {la}}} - \kappa_{{\rm {lb}}}) / \kappa_{{\rm {lb}}}$',
			os.path.join(folder, 'relative_map.png'), uneven=True)

	v = diff[np.isfinite(diff)]
	plt.figure(figsize=(8, 5))
	plt.hist(v, bins=60, density=True, color='#0072B2', alpha=0.6)
	if len(v) > 2 and np.ptp(v) > 0:
		x = np.linspace(v.min(), v.max(), 300)
		plt.plot(x, gaussian_kde(v)(x), color='#0072B2')
	plt.axvline(0, **REF)
	plt.xlabel(dlabel, fontsize=12)
	plt.ylabel('Probability density', fontsize=12)
	plt.title(f'Distribution of the differences, {tag}', fontsize=12)
	plt.savefig(os.path.join(folder, 'distribution.png'), dpi=DPI, bbox_inches='tight')
	plt.close()

	for along, targets, grid in (('T', R_SLICES, cr), ('R', T_SLICES, ct)):
		plt.figure(figsize=(8, 5))
		cols = plt.cm.viridis(np.linspace(0, 0.95, len(targets)))
		fixed = 'R' if along == 'T' else 'T'
		for c, target in zip(cols, targets):
			j = int(np.argmin(np.abs(grid - target)))
			x, y = (ct, diff[:, j]) if along == 'T' else (cr, diff[j, :])
			plt.plot(x, y, color=c, label=rf'$\log {fixed} = {target}$')
		plt.axhline(0, **REF)
		plt.xlabel(rf'$\log {along}$', fontsize=12)
		plt.ylabel(dlabel, fontsize=12)
		plt.title(f'Difference along log {along}, {tag}', fontsize=12)
		plt.legend(fontsize=8, ncol=2, frameon=False)
		plt.savefig(os.path.join(folder, f'dlogk_along_{along}.png'), dpi=DPI, bbox_inches='tight')
		plt.close()

	gt, gr = np.gradient(diff, ct, cr)
	heatmap(gt, ct, cr, 'PuOr', rf'$\partial \Delta \log \kappa / \partial \log T$, {tag}',
			'Derivative along log T', os.path.join(folder, 'derivative_logT.png'), zero_line=False)
	heatmap(gr, ct, cr, 'BrBG', rf'$\partial \Delta \log \kappa / \partial \log R$, {tag}',
			'Derivative along log R', os.path.join(folder, 'derivative_logR.png'), zero_line=False)
