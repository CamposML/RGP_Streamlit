import streamlit as st

from models.bolus import calculate_ft_mic_bolus
from models.infusion import calculate_ft_mic_infusion
from core.simulation import monte_carlo_simulation
from core.cfr import calculate_cfr

from ui.inputs import get_pk_inputs, get_regimen_inputs
from ui.mic import get_selected_mic_range, get_mic_distribution_input
from ui.outputs import (
    render_pta_table,
    render_cfr_table,
    render_pta_plot,
    render_cfr_plot,
    render_downloads,
)


def initialize_session_state():
    if "simulation_results" not in st.session_state:
        st.session_state.simulation_results = None
    if "cfr_results" not in st.session_state:
        st.session_state.cfr_results = None
    if "last_mic_list" not in st.session_state:
        st.session_state.last_mic_list = None
    if "last_regimens" not in st.session_state:
        st.session_state.last_regimens = None
    if "last_run_signature" not in st.session_state:
        st.session_state.last_run_signature = None
    if "last_route" not in st.session_state:
        st.session_state.last_route = None


def main():
    st.title("Pharmacokinetic PTA and CFR Simulator")
    
    route = st.sidebar.selectbox(
        "Administration Route",
        options=["IV Bolus", "IV Infusion"],
        index=0,
    )

    st.write(
        "This app calculates the Probability of Target Attainment (PTA) and "
        "Cumulative Fraction Response (CFR) for various dosing regimens."
    )


    initialize_session_state()

    if st.session_state.last_route is None:
        st.session_state.last_route = route
    elif st.session_state.last_route != route:
        st.session_state.regimens = []
        st.session_state.simulation_results = None
        st.session_state.cfr_results = None
        st.session_state.last_mic_list = None
        st.session_state.last_regimens = None
        st.session_state.last_run_signature = None
        st.session_state.last_route = route
        st.rerun()

    pk_inputs = get_pk_inputs()
    regimens = get_regimen_inputs(route)
    mic_list = get_selected_mic_range()

    if mic_list is None:
        return

    mic_distribution, total_count = get_mic_distribution_input(mic_list)

    if not regimens:
        st.info("Please add at least one regimen combination from the sidebar.")

    if total_count == 0:
        st.info("Please enter at least one non-zero MIC count.")

    current_signature = {
        "pk_inputs": pk_inputs,
        "regimens": [regimen.copy() for regimen in regimens],
        "mic_list": mic_list.copy(),
        "mic_distribution": mic_distribution.copy(),
        "route": route,
    }
    
    if route == "IV Bolus":
        ft_mic_function = calculate_ft_mic_bolus
    elif route == "IV Infusion":
        ft_mic_function = calculate_ft_mic_infusion
    else:
        ft_mic_function = None

    if (
        st.session_state.simulation_results is not None
        and st.session_state.last_run_signature is not None
        and current_signature != st.session_state.last_run_signature
    ):
        st.warning("Inputs have changed since the last run. Click 'Run Simulation' to update results.")

    if st.sidebar.button("Run Simulation"):
        
        with st.spinner("Simulating..."):
            results = monte_carlo_simulation(
                regimens=regimens,
                fu_mean=pk_inputs["fu_mean"],
                fu_std=pk_inputs["fu_std"],
                vd_mean=pk_inputs["vd_mean"],
                vd_std=pk_inputs["vd_std"],
                clt_mean=pk_inputs["clt_mean"],
                clt_std=pk_inputs["clt_std"],
                mics=mic_list,
                num_patients=pk_inputs["num_patients"],
                target=pk_inputs["target"],
                ft_mic_function=ft_mic_function,
            )

            cfr_results = calculate_cfr(results, mic_distribution)

        st.session_state.simulation_results = results
        st.session_state.cfr_results = cfr_results
        st.session_state.last_mic_list = mic_list.copy()
        st.session_state.last_regimens = [regimen.copy() for regimen in regimens]
        st.session_state.last_run_signature = current_signature
        
        st.rerun()

    if st.session_state.simulation_results is not None and st.session_state.cfr_results is not None:
        results = st.session_state.simulation_results
        cfr_results = st.session_state.cfr_results
        saved_mic_list = st.session_state.last_mic_list
        saved_regimens = st.session_state.last_regimens

        st.write("### Current displayed results")
        st.caption("These results remain fixed until you click 'Run Simulation' again.")

        df_pta = render_pta_table(results, saved_regimens, saved_mic_list)
        df_cfr = render_cfr_table(cfr_results)
        render_pta_plot(results, saved_mic_list)
        render_cfr_plot(cfr_results)
        render_downloads(df_pta, df_cfr)


if __name__ == "__main__":
    main()