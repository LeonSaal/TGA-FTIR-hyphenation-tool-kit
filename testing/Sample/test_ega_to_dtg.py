import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from TGA_FTIR_tools import Sample, SampleInfo


def constant_loss(interval_s, time_unit):
    sample = Sample()
    sample.name = "constant"
    sample.alias = sample.name
    sample._info = SampleInfo(sample.name, info={"gases": ["A"]})
    sample.calibrated = True

    # The constant signal integrates to 120 over 121 readings. After removing
    # the intercept this gives 120 µmol, or 1.2 mg over 120 intervals.
    sample.linreg = pd.DataFrame({
        "slope": pd.array([8e5], dtype="pint[1/mol]"),
        "intercept": [24.0],
        "molmass": pd.array([10.0], dtype="pint[g/mol]"),
    }, index=["A"])
    n = np.arange(1, 122)
    time = pd.Series(n * interval_s, dtype="pint[s]").pint.to(time_unit)
    sample.data = pd.DataFrame({
        ("env", "time"): time,
        ("env", "sample_temp"): pd.array(20 + n, dtype="pint[degC]"),
        ("tga", "sample_mass"): pd.array(30 - 0.01 * n, dtype="pint[mg]"),
        ("ega", "A"): pd.array(np.ones(len(n)), dtype="pint[dimensionless]"),
    })
    sample.post_init_tga()
    return sample


@pytest.mark.parametrize("interval_s, time_unit", [(1, "min"), (2, "s")])
@pytest.mark.parametrize("x_axis", ["sample_temp", "time"])
def test_reconstruct_mass_loss_rate(interval_s, time_unit, x_axis):
    sample = constant_loss(interval_s, time_unit)
    ax = sample.plot("EGA_to_DTG", x_axis=x_axis)
    try:
        stack, residuals = plt.gcf().axes[:2]
        measured = stack.lines[0].get_ydata(orig=False)
        error = residuals.lines[0].get_ydata(orig=False)
        np.testing.assert_allclose(measured, 0.6 / interval_s, atol=1e-10)
        np.testing.assert_allclose(error, 0, atol=1e-10)
        assert ax is stack
    finally:
        plt.close(ax.figure)


def test_save_reconstruction(tmp_path):
    sample = constant_loss(1, "s")
    # Missing values in an unrelated channel must not drop any readings.
    sample.data[("tga", "heat_flow")] = np.nan
    directory = tmp_path / "output"
    ax = sample.plot("EGA_to_DTG", ylim=[0, 1], save=True, save_dir=directory)
    try:
        assert ax.get_ylim() == (0, 1)
        assert (directory / "constant_IRDTG.png").is_file()
        data = pd.read_excel(directory / "constant_IRDTG.xlsx")
        np.testing.assert_allclose(data["time"], np.arange(1, 122) / 60)
        np.testing.assert_allclose(data["A"], 0.6)
        np.testing.assert_allclose(data["dtg"], data["A"], atol=1e-10)
    finally:
        plt.close(ax.figure)
