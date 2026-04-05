import streamlit as st


def get_pk_inputs():
    st.sidebar.header("Input Parameters")

    col1, col2 = st.sidebar.columns(2)
    with col1:
        fu_mean = st.number_input("fu Mean", value=0.073, format="%.3f")
    with col2:
        fu_std = st.number_input("fu SD", value=0.032, format="%.3f")

    col1, col2 = st.sidebar.columns(2)
    with col1:
        vd_mean = st.number_input("Vd Mean (L)", value=7.8, format="%.1f")
    with col2:
        vd_std = st.number_input("Vd SD (L)", value=5.4, format="%.1f")

    col1, col2 = st.sidebar.columns(2)
    with col1:
        clt_mean = st.number_input("CL Mean (L/h)", value=0.83, format="%.2f")
    with col2:
        clt_std = st.number_input("CL SD (L/h)", value=0.83, format="%.2f")

    col1, col2 = st.sidebar.columns(2)
    with col1:
        target = st.number_input("Target (%fT > MIC)", value=55, step=1)
    with col2:
        num_patients = st.number_input("Patients", value=5000, step=100)

    return {
        "fu_mean": fu_mean,
        "fu_std": fu_std,
        "vd_mean": vd_mean,
        "vd_std": vd_std,
        "clt_mean": clt_mean,
        "clt_std": clt_std,
        "target": target,
        "num_patients": int(num_patients),
    }

def get_regimen_inputs(route):
    if "regimens" not in st.session_state:
        st.session_state.regimens = []

    st.sidebar.subheader("Add Regimen Combination")

    col1, col2 = st.sidebar.columns(2)
    with col1:
        dose_input = st.number_input("Dose (mg)", value=2000, step=100)
    with col2:
        interval_input = st.number_input("Interval (h)", value=24, min_value=1, max_value=24, step=1)

    infusion_time_input = None
    if route == "IV Infusion":
        infusion_time_input = st.sidebar.number_input(
            "Infusion time (h)",
            value=3.0,
            min_value=0.01,
            step=0.5,
        )

    if st.sidebar.button("Add Regimen"):
        regimen = {
            "dose": dose_input,
            "interval_h": interval_input,
            "infusion_time_h": infusion_time_input if route == "IV Infusion" else None,
            "ka": None,
            "F": None,
        }

        if regimen not in st.session_state.regimens:
            st.session_state.regimens.append(regimen)

    if st.session_state.regimens:
        regimen_list = []
        for regimen in st.session_state.regimens:
            if regimen["infusion_time_h"] is not None:
                regimen_list.append(
                    f"- Dose: {regimen['dose']} mg, Interval: {regimen['interval_h']} h, Infusion: {regimen['infusion_time_h']} h"
                )
            else:
                regimen_list.append(
                    f"- Dose: {regimen['dose']} mg, Interval: {regimen['interval_h']} h"
                )

        st.sidebar.markdown("**Current Regimens:**\n" + "\n".join(regimen_list))
    else:
        st.sidebar.info("No regimen combinations added yet.")

    return st.session_state.regimens