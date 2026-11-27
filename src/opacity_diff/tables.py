"""Finding the tables of each set and pairing them by composition."""

import glob
import os

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from agbtools.opacity import read_mesa_table, read_table


def read_any(path):
	"""A table in either layout: MESA's lowT_*.data (a 'form version' header) or the
	Ferguson et al. (2005) layout (X = and Z = in the first line)."""
	with open(path) as f:
		head = f.readline() + f.readline()
	return read_mesa_table(path) if 'form' in head and 'version' in head else read_table(path)


def find_tables(folder):
	"""{(X, Z): path} for every table in a folder. Files that are not tables are skipped."""
	out = {}
	for f in sorted(glob.glob(os.path.join(folder, '*'))):
		if not os.path.isfile(f):
			continue
		try:
			_, _, _, x, z = read_any(f)
		except Exception:
			continue
		out[(round(x, 6), round(z, 6))] = f
	return out


def common_comps(sets, x=None, z=None):
	"""Compositions present in every set, sorted by Z then X, optionally only one X or Z."""
	keys = set.intersection(*[set(s) for s in sets])
	if x is not None:
		keys = {k for k in keys if np.isclose(k[0], x)}
	if z is not None:
		keys = {k for k in keys if np.isclose(k[1], z)}
	return sorted(keys, key=lambda c: (c[1], c[0]))


def native_grid(tables, t_range, r_range):
	"""Table points shared by all tables inside the given log T and log R ranges."""
	t = set.intersection(*[set(np.round(tb[0], 3)) for tb in tables])
	r = set.intersection(*[set(np.round(tb[1], 3)) for tb in tables])
	t = np.array(sorted(v for v in t if t_range[0] - 1e-6 <= v <= t_range[1] + 1e-6))
	r = np.array(sorted(v for v in r if r_range[0] - 1e-6 <= v <= r_range[1] + 1e-6))
	return t, r


def on_grid(tb, ct, cr, interp):
	"""log kappa of one table at the grid (ct, cr): the table points themselves, or cubic
	interpolation onto a finer grid."""
	t, r, k = tb[0], tb[1], tb[2]
	if interp:
		f = RegularGridInterpolator((t, r), k, method='cubic', bounds_error=False)
		tt, rr = np.meshgrid(ct, cr, indexing='ij')
		return f((tt, rr))
	it = [int(np.argmin(np.abs(t - v))) for v in ct]
	ir = [int(np.argmin(np.abs(r - v))) for v in cr]
	return k[np.ix_(it, ir)]
