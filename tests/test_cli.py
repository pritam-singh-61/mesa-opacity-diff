import numpy as np
import pandas as pd

from agbtools.opacity import mesa_table_name, write_mesa_table
from opacity_diff.cli import compare, main


def make_set(folder, shift):
	"""A set of eight tables (two X, four Z), shifted by shift in log kappa."""
	folder.mkdir()
	logt = np.round(np.arange(2.9, 4.21, 0.05), 3)
	logr = np.arange(-8.0, 1.01, 0.5)
	tt, rr = np.meshgrid(logt, logr, indexing='ij')
	for x in (0.0, 0.7):
		for z in (0.001, 0.02):
			k = -2 + tt - 0.1 * rr + x + shift * (tt > 3.5)
			write_mesa_table(str(folder / mesa_table_name(x, z)), logt, logr, k, x, z)


def test_compare(tmp_path):
	"""Finds the known difference between two sets."""
	make_set(tmp_path / 'a', 0.0)
	make_set(tmp_path / 'b', 0.25)
	out = tmp_path / 'out'
	stats = compare([str(tmp_path / 'a'), str(tmp_path / 'b')], ['A', 'B'], str(out), plots=False)
	assert len(stats) == 4
	assert np.allclose(stats.max_abs_dlogk, 0.25, atol=1e-3)
	assert (stats.logT_at_max > 3.5).all()
	assert pd.read_csv(out / 'differences.csv').shape[0] == 4


def test_window(tmp_path):
	"""Checks --window and the X and Z filters."""
	make_set(tmp_path / 'a', 0.0)
	make_set(tmp_path / 'b', 0.25)
	stats = compare([str(tmp_path / 'a'), str(tmp_path / 'b')], ['A', 'B'], str(tmp_path / 'o'),
	                z=0.02, window=(2.9, 3.4), plots=False)
	assert len(stats) == 2
	assert np.allclose(stats.max_abs_dlogk, 0.0, atol=1e-3)


def test_command_line(tmp_path):
	"""Runs the command line with the figures."""
	make_set(tmp_path / 'a', 0.0)
	make_set(tmp_path / 'b', 0.25)
	out = tmp_path / 'out'
	main([str(tmp_path / 'a'), str(tmp_path / 'b'), '--labels', 'A,B', '--out', str(out),
	      '--x', '0.7', '--z', '0.02', '--grid', '10x30'])
	assert (out / 'z0.02_x0.7' / 'A_vs_B' / 'dlogk_map.png').exists()
	assert (out / 'z0.02_x0.7' / 'all' / 'slices_fixed_R').is_dir()
