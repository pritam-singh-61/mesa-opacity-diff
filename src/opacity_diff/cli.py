"""opacity-diff: compare two or more sets of low-temperature opacity tables."""

import argparse
import itertools
import os

import matplotlib

matplotlib.use('Agg')

import numpy as np
import pandas as pd

from agbtools.runs import mstr
from opacity_diff.plots import pair, slices
from opacity_diff.tables import common_comps, find_tables, native_grid, on_grid, read_any


def compare(folders, labels, out, grid=None, x=None, z=None, t_range=(2.9, 4.2),
			r_range=(-8.0, 1.0), window=None, plots=True):
	"""Compares the tables in several folders, composition by composition.

	grid=(nR, nT) interpolates every table (cubic) onto a regular grid; None uses the table
	points that all sets share. window=(logT_lo, logT_hi) limits the statistics to part of
	the table. Writes the figures under out/ and returns the statistics as a DataFrame.
	"""
	found = [find_tables(f) for f in folders]
	for lab, f in zip(labels, found):
		print(f'  {lab}: {len(f)} tables')
	keys = common_comps(found, x, z)
	print(f'  {len(keys)} compositions in every set')
	rows = []
	for n, key in enumerate(keys, 1):
		tables = [read_any(f[key]) for f in found]
		if grid is None:
			ct, cr = native_grid(tables, t_range, r_range)
			interp = False
		else:
			ct, cr = np.linspace(*t_range, grid[1]), np.linspace(*r_range, grid[0])
			interp = True
		k = [on_grid(tb, ct, cr, interp) for tb in tables]
		xs, zs = mstr(key[0]), mstr(key[1])
		tag = f'X = {xs}, Z = {zs}'
		base = os.path.join(out, f'z{zs}_x{xs}')
		win = np.ones(len(ct), bool) if window is None else (ct >= window[0]) & (ct <= window[1])
		for (ia, la), (ib, lb) in itertools.combinations(enumerate(labels), 2):
			d = (k[ia] - k[ib])[win]
			d = d[np.isfinite(d)]
			i = np.unravel_index(np.nanargmax(np.abs(np.where(win[:, None], k[ia] - k[ib], np.nan))),
								 k[ia].shape)
			rows.append(dict(X=key[0], Z=key[1], a=la, b=lb, max_abs_dlogk=float(np.max(np.abs(d))),
							 mean_dlogk=float(np.mean(d)), median_dlogk=float(np.median(d)),
							 logT_at_max=float(ct[i[0]]), logR_at_max=float(cr[i[1]])))
			if plots:
				pair(la, lb, k[ia], k[ib], ct, cr, tag, os.path.join(base, f'{la}_vs_{lb}'))
		if plots:
			slices(labels, k, ct, cr, tag, os.path.join(base, 'all'))
		print(f'\r  {n} / {len(keys)} compositions', end='', flush=True)
	print()
	stats = pd.DataFrame(rows)
	os.makedirs(out, exist_ok=True)
	stats.to_csv(os.path.join(out, 'differences.csv'), index=False, float_format='%.5g')
	return stats


def main(argv=None):
	"""Command line: opacity-diff."""
	p = argparse.ArgumentParser(
		prog='opacity-diff',
		description='Compare two or more sets of low-temperature opacity tables. Tables are '
					'paired by X and Z; both MESA lowT_*.data files and the Ferguson et al. '
					'(2005) layout are read.')
	p.add_argument('folders', nargs='+', help='folders with one set of tables each')
	p.add_argument('--labels', help='comma-separated names of the sets (default: folder names)')
	p.add_argument('--out', default='opacity_diff_output', help='output folder')
	p.add_argument('--grid', help='interpolate onto a regular grid of nR x nT points, e.g. 19x131')
	p.add_argument('--x', type=float, help='only tables with this X')
	p.add_argument('--z', type=float, help='only tables with this Z')
	p.add_argument('--window', nargs=2, type=float, metavar=('LOGT_LO', 'LOGT_HI'),
				   help='compute the statistics only in this log T range')
	p.add_argument('--no-plots', action='store_true', help='write only differences.csv')
	a = p.parse_args(argv)
	if len(a.folders) < 2:
		p.error('give at least two folders')
	labels = a.labels.split(',') if a.labels else [os.path.basename(f.rstrip('/\\')) for f in a.folders]
	if len(labels) != len(a.folders):
		p.error('give one label per folder')
	grid = tuple(int(v) for v in a.grid.lower().split('x')) if a.grid else None
	stats = compare(a.folders, labels, a.out, grid, a.x, a.z, window=a.window, plots=not a.no_plots)
	if len(stats):
		g = stats.groupby(['a', 'b']).max_abs_dlogk
		for (la, lb), v in g:
			print(f'  {la} - {lb}: largest |dlog kappa| {v.max():.3f} dex '
				  f'(median over compositions {v.median():.3f})')
	print(f'Done. Results in {a.out}')
