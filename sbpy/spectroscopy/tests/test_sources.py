# Licensed under a 3-clause BSD style license - see LICENSE.rst

import pytest
import numpy as np
import astropy.units as u
from astropy.modeling.models import BlackBody
from astropy.utils.exceptions import AstropyUserWarning
import astropy.constants as const
synphot = pytest.importorskip("synphot")

from ..sources import (BlackbodySource, SpectralSource, Reddening)
from ..core import SpectralGradient
from ...photometry import bandpass
from ...units import hundred_nm

V = bandpass('johnson v')
I = bandpass('cousins i')


class Star(SpectralSource):
    def __init__(self):
        super().__init__(synphot.SourceSpectrum(
            synphot.ConstFlux1D, amplitude=1 * u.W / u.m**2 / u.um))


class TestSpectralSource:
    @pytest.mark.parametrize('wfb, interpolate', (
        ([V], False),
        ([1] * u.um, True),
        ([1, 2, 3] * u.um, False)
    ))
    def test_observe(self, wfb, interpolate):
        s = Star()
        fluxd = s.observe(wfb, unit='W/(m2 um)', interpolate=interpolate)
        assert np.isclose(fluxd.value, 1.0).all()

    def test_observe_bad_wfb(self):
        with pytest.raises(TypeError):
            s = Star()
            s.observe(np.arange(5))

    @pytest.mark.parametrize('wfb, unit, atol', (
        ((V, I), u.ABmag, 0.006),
        ((600 * u.nm, 750 * u.nm), u.ABmag, 1e-6),
        ((750 * u.GHz, 600 * u.GHz), u.ABmag, 1e-6),
    ))
    def test_color_index(self, wfb, unit, atol):
        s = Star()
        eff_wave, ci = s.color_index(wfb, unit)
        test = -5 * np.log10((eff_wave.min() / eff_wave.max()).value)
        assert np.isclose(ci.value, test, atol=atol)

    def test_color_index_typeerror(self):
        s = Star()
        with pytest.raises(TypeError):
            s.color_index(np.arange(2), unit=u.ABmag)

    def test_redden(self):
        s = Star()
        s._description = 'Test star spectrum'
        S = SpectralGradient(14 * u.percent / hundred_nm, wave0=0.55 * u.um)
        s_r = s.redden(S)
        assert u.isclose(s_r(0.45 * u.um), 0.86 * u.W / (u.m**2 * u.um))
        assert u.isclose(s_r(0.65 * u.um), 1.14 * u.W / (u.m**2 * u.um))
        assert s_r.description == (
            'Test star spectrum reddened by {} at {}'
            .format(14 * u.percent / hundred_nm, 0.55 * u.um)
        )


class TestBlackbodySource:
    @pytest.mark.parametrize('T', (
        300, 300 * u.K
    ))
    def test_init_temperature(self, T):
        BB = BlackbodySource(T)
        assert BB.T.value == 300

    def test_init_temperature_error(self):
        with pytest.raises(TypeError):
            BlackbodySource()

    def test_repr(self):
        BB = BlackbodySource(278)
        assert repr(BB) == '<BlackbodySource: T=278.0 K>'

    @pytest.mark.parametrize(
        'unit', ('W / (m2 um sr)', 'erg / (s cm2 Hz sr)')
    )
    def test_call(self, unit):
        B = BlackBody(
            temperature=300 * u.K,
            scale=((const.R_sun.to('au') / const.au)**2) * u.Unit(unit)
        )
        w = np.logspace(-0.5, 3) * u.um
        f = B(w) * np.pi * u.sr
        BB = BlackbodySource(300 * u.K)
        test = BB(w, unit=f.unit).value
        assert np.allclose(test, f.value)


class TestReddening:
    def test_linear_extrapolation(self):
        S = SpectralGradient(30 * u.percent / hundred_nm, wave0=550 * u.nm)
        r = Reddening(S)
        assert u.allclose(r.waveset, [550, 1100] * u.nm)
        with pytest.warns(AstropyUserWarning, match='negative flux'):
            values = r([100, 450, 550, 1100, 1200] * u.nm)
        assert np.allclose(values, [0, 0.7, 1, 2.65, 2.95])

    def test_force_extrapolation(self):
        S = SpectralGradient(14 * u.percent / hundred_nm, wave0=550 * u.nm)
        r = Reddening(S)
        assert r.force_extrapolation()
        assert np.allclose(r([450, 1200] * u.nm), [1, 1.77])

    def test_init(self):
        S = SpectralGradient(14 * u.percent / hundred_nm, wave0=0.55 * u.um)
        r = Reddening(S)
        assert np.isclose(r(0.45 * u.um), 1 - 0.14)
        assert np.isclose(r(0.55 * u.um), 1.)
        assert np.isclose(r(0.65 * u.um), 1 + 0.14)
        # test exception
        S = SpectralGradient(14 * u.percent / hundred_nm)
        with pytest.raises(ValueError):
            r = Reddening(S)
        # test quantity input
        with pytest.raises(u.UnitsError):
            r = Reddening(14 * u.percent)
