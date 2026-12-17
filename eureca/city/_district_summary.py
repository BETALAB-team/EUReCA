"""Build the district energy and emissions summary table."""

import pandas as pd


FUELS = ("Gas", "Grid", "Coal", "Oil", "Wood", "Solar")


def building_emissions_by_scope(results):
    """Yield each building's interval contributions in the district export's tonnes.

    The legacy building schema labels all scoped series as kg. The district
    convention uses the non-grid values directly and converts grid kg to tonnes.
    Each input already covers its timestep.
    """
    for scope in (1, 2, 3):
        for fuel in FUELS:
            if fuel == "Grid":
                tonnes = results[f"Grid  CO2 Emission Scope {scope} [kg CO2]"] / 1000
            else:
                tonnes = results[f"{fuel} CO2 Emission Scope {scope} [kg CO2]"].iloc[:, 0]
            yield f"{fuel} CO2 Emission Scope {scope} [ton CO2]", tonnes


def district_summary(district_hourly_results, timesteps_per_hour, total_area_m2):
    """Return the summary rows in the order expected by the district CSV export."""
    gas_Sm3 = district_hourly_results["Gas consumption [Sm3]"].sum()
    elec_MWh = district_hourly_results["Electric Load [MW]"].sum() / timesteps_per_hour
    oil_L = district_hourly_results["Oil consumption [L]"].sum()
    wood_kg = district_hourly_results["Wood consumption [kg]"].sum()

    pe_tot_MWh = district_hourly_results["Total Primary Energy [MW]"].sum() / timesteps_per_hour
    pe_nren_MWh = district_hourly_results["Non-Renewable Primary Energy [MW]"].sum() / timesteps_per_hour

    pe_ren_MWh = pe_tot_MWh - pe_nren_MWh

    co2_scope1, co2_scope2, co2_scope3 = (
        sum(
            district_hourly_results[f"{fuel} CO2 Emission Scope {scope} [ton CO2]"].sum()
            for fuel in FUELS
        )
        for scope in (1, 2, 3)
    )

    co2_scope23 = co2_scope2 + co2_scope3
    co2_tot_ton = co2_scope1 + co2_scope23

    pe_values = [pe_tot_MWh, pe_nren_MWh, pe_ren_MWh]
    pe_div = 1000.0 if max(pe_values) >= 10000 else 1.0
    pe_unit = "GWh" if pe_div == 1000.0 else "MWh"

    pe_tot_scaled = pe_tot_MWh / pe_div
    pe_nren_scaled = pe_nren_MWh / pe_div
    pe_ren_scaled = pe_ren_MWh / pe_div

    co2_values = [co2_scope1, co2_scope23, co2_tot_ton]
    co2_div = 1000.0 if max(co2_values) >= 10000 else 1.0
    co2_unit = "kton CO2" if co2_div == 1000.0 else "ton CO2"

    co2_s1_scaled = co2_scope1 / co2_div
    co2_s23_scaled = co2_scope23 / co2_div
    co2_tot_scaled = co2_tot_ton / co2_div

    if total_area_m2 > 0:
        pe_tot_spec = (pe_tot_MWh * 1000) / total_area_m2
        pe_nren_spec = (pe_nren_MWh * 1000) / total_area_m2
        pe_ren_spec = (pe_ren_MWh * 1000) / total_area_m2

        co2_s1_spec = (co2_scope1 * 1000) / total_area_m2
        co2_s23_spec = (co2_scope23 * 1000) / total_area_m2
        co2_tot_spec = (co2_tot_ton * 1000) / total_area_m2
    else:
        pe_tot_spec = pe_nren_spec = pe_ren_spec = 0.0
        co2_s1_spec = co2_s23_spec = co2_tot_spec = 0.0

    rows = [
        ["Gas consumption", gas_Sm3, "Sm3", "", ""],
        ["Electric consumption", elec_MWh, "MWh", "", ""],
        ["Oil consumption", oil_L, "L", "", ""],
        ["Wood consumption", wood_kg, "kg", "", ""],

        ["Primary Energy", pe_tot_scaled, pe_unit, pe_tot_spec, "kWh/m2"],
        ["Non Renewable Primary Energy", pe_nren_scaled, pe_unit, pe_nren_spec, "kWh/m2"],
        ["Renewable Primary Energy", pe_ren_scaled, pe_unit, pe_ren_spec, "kWh/m2"],

        ["Direct CO2 Emission Scope 1", co2_s1_scaled, co2_unit, co2_s1_spec, "kg/m2"],
        ["Indirect CO2 Emission Scope 2+3", co2_s23_scaled, co2_unit, co2_s23_spec, "kg/m2"],
        ["Total CO2 Emission", co2_tot_scaled, co2_unit, co2_tot_spec, "kg/m2"],

        [],
        [
            "",
            "Renewable Primary Energy [MWh]",
            "Non Renewable Primary Energy [MWh]",
            "CO2 Scope 1 [ton CO2]",
            "CO2 Scope 2 [ton CO2]",
            "CO2 Scope 3 [ton CO2]",
        ],
    ]

    for fuel in FUELS:
        energy_label = "Grid Electricity" if fuel == "Grid" else fuel
        renewable_energy = district_hourly_results[
            f"{energy_label} Primary Renewable Energy [MW]"
        ].sum() / timesteps_per_hour
        nonrenewable_energy = district_hourly_results[
            f"{energy_label} Primary Non-Renewable Energy [MW]"
        ].sum() / timesteps_per_hour
        emissions_by_scope = [
            district_hourly_results[f"{fuel} CO2 Emission Scope {scope} [ton CO2]"].sum()
            for scope in (1, 2, 3)
        ]
        rows.append([fuel, renewable_energy, nonrenewable_energy, *emissions_by_scope])

    return pd.DataFrame(rows)
