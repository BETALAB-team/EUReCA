"""Paired TABULA gain and boundary diagnostics, isolated from production models."""
import numpy as np
from scipy.interpolate import splev, splrep


STAGES = ("national_season", "sky", "boundary", "diffuse", "solar", "flat",
          "internal", "combined", "no_solar", "no_internal")


def residential_watts(area, units):
    """Simplified sensible gain per building, with the cap applied per dwelling."""
    a = area / units
    return units * (7.987 * a - .0353 * a**2 if a <= 120 else 450.)


def window_case(window, g, stage):
    """Encode fixed shading in both optical profiles, including diffuse light."""
    if stage not in ("diffuse", "solar", "no_solar", "combined"):
        return
    angles = window.alpha2
    total = window.solar_heat_gain_coef_abs_alpha
    radiant = window.Ts_abs_alpha
    fraction = np.divide(radiant, total, out=np.zeros_like(total), where=total > 0)
    fraction[-1] = fraction[-2]
    if stage == "no_solar":
        total = np.zeros_like(total)
    elif stage != "diffuse":
        total = np.full_like(total, .9 * g)
        # Keep the normal-incidence split fixed for the reference g-value.
        fraction[:] = fraction[0]
    # Match the solvers' backing field. The public external getter returns
    # the internal coefficient in this revision of SimpleWindow.
    total = total * window._shading_coef_ext
    window.shading_coef_ext = 1.
    window.solar_heat_gain_coef_profile = splrep(angles, total, s=0)
    window.solar_heat_gain_coef_profile_rad = splrep(angles, total * fraction, s=0)
    window.solar_heat_gain_coef_profile_conv = splrep(angles, total * (1 - fraction), s=0)


def solar_watts(zone, weather, model):
    """Reconstruct incoming window heat before distribution to thermal nodes."""
    gains = np.zeros(8760)
    for s in zone._surface_list:
        if s.surface_type != "ExtWall" or not s._glazed_area:
            continue
        w = s.window
        irr = weather.hourly_data_irradiances[s._azimuth_round][s._height_round]
        direct = irr["direct"]
        diffuse = irr["global"] - direct
        shade = w._shading_coef_ext * w._shading_coef_int
        angular = w.solar_heat_gain_coef_profile
        beam = splev(irr["AOI"], angular) * direct * shade
        sky = splev(70, angular) * diffuse * (shade if model == "1C" else 1.)
        gains += s._glazed_area * (1 - w.frame_factor) * (beam + sky)
    return gains


def prepare(zone, use, weather, winter, model, stage):
    from eureca.building.occupant.internal_load import InternalLoad

    area = zone._net_floor_area
    units = zone.number_of_units
    solar = solar_watts(zone, weather, model)
    conv, rad = (sum(load.get_loads(area=area)[i] for load in use.zone_gains(units))
                 for i in (0, 1))
    if stage in ("flat", "internal", "combined", "no_internal"):
        target = residential_watts(area, units)
        if stage == "flat":
            target = (conv + rad).mean()
        if stage == "no_internal":
            target = 0.
        share = conv.sum() / (conv + rad).sum()

        class SensibleAdjustment(InternalLoad):
            # Leave actual electricity consumption and vapour production intact.
            def get_loads(self, area=None):
                return (target * share - conv, target * (1 - share) - rad,
                        np.zeros_like(conv), np.zeros_like(conv))

        zone.add_internal_load(SensibleAdjustment("Sensible adjustment", 1.,
                                                 use.heat_gains["people"].schedule))
        sensible = np.full_like(conv, target)
    else:
        sensible = conv + rad
    return dict(solar_winter=solar[winter].sum() / (1000 * area),
                internal_winter=sensible[winter].sum() / (1000 * area),
                internal_w_m2=sensible.mean() / area)


def check_pairs(results):
    """Check that the experiments perturbed only the intended input channels."""
    for code, rows in results.groupby("type"):
        cases = rows.set_index("stage")
        assert cases.index.is_unique and set(cases.index) == set(STAGES)
        base = cases.loc["national_season"]
        for key in ("windows", "units", "dhw", "ach", "heating_days", "area"):
            assert cases[key].nunique() == 1
        for key, changed in (
            ("ua", ["boundary", "combined"]),
            ("solar_winter", ["diffuse", "solar", "combined", "no_solar"]),
            ("internal_winter", ["flat", "internal", "combined", "no_internal"]),
        ):
            np.testing.assert_allclose(cases.drop(changed)[key], base[key], atol=.002)
        assert cases.loc["no_solar", "solar_winter"] == 0
        assert cases.loc["no_internal", "internal_winter"] == 0
        assert abs(cases.loc["flat", "internal_w_m2"] - base.internal_w_m2) < .002
        if code.startswith("SFH"):
            assert abs(base.heating - cases.loc["boundary", "heating"]) < .01
        if base.model == "1C":
            assert abs(base.heating - cases.loc["diffuse", "heating"]) < .01
    baseline = results.loc[results.stage == "national_season"].set_index("type").heating
    results["reduction"] = (results["type"].map(baseline) - results.heating).round(3)
