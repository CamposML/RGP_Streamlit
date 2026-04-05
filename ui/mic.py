import streamlit as st
import pandas as pd


MIC_SERIES = [
    0.00012207, 0.00024414, 0.00048828, 0.00097656,
    0.00195312, 0.00390625, 0.0078125, 0.015625,
    0.03125, 0.0625, 0.125, 0.25, 0.5, 1, 2, 4,
    8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096
]


def format_mic_label(value):
    return f"{value:g}"


def get_selected_mic_range():
    st.sidebar.subheader("MIC Range")

    col1, col2 = st.sidebar.columns(2)

    with col1:
        lower_mic = st.selectbox(
            "Lowest MIC",
            options=MIC_SERIES,
            index=10,
            format_func=format_mic_label,
        )

    with col2:
        upper_mic = st.selectbox(
            "Highest MIC",
            options=MIC_SERIES,
            index=18,
            format_func=format_mic_label,
        )
    
    lower_index = MIC_SERIES.index(lower_mic)
    upper_index = MIC_SERIES.index(upper_mic)

    if lower_index > upper_index:
        st.sidebar.error("Lowest MIC must be less than or equal to highest MIC.")
        return None

    return MIC_SERIES[lower_index: upper_index + 1]


def get_mic_distribution_input(selected_mics):
    st.sidebar.subheader("MIC Distribution")
    st.sidebar.write(
        "Enter the absolute number of isolates for each MIC. "
        "The app will normalize these counts internally."
    )

    if "mic_counts" not in st.session_state:
        st.session_state.mic_counts = {}

    st.session_state.mic_counts = {
        mic: int(st.session_state.mic_counts.get(mic, 0))
        for mic in selected_mics
    }

    st.sidebar.markdown("**MIC (mg/L) — Count**")

    total_count = 0

    for mic in selected_mics:
        col1, col2 = st.sidebar.columns([1, 1])

        with col1:
            st.write(f"{format_mic_label(mic)}")

        with col2:
            count = st.number_input(
                label=f"Count for MIC {format_mic_label(mic)}",
                min_value=0,
                step=1,
                value=int(st.session_state.mic_counts.get(mic, 0)),
                key=f"mic_count_{mic}",
                label_visibility="collapsed",
            )

        st.session_state.mic_counts[mic] = int(count)
        total_count += int(count)

    if total_count == 0:
        st.sidebar.warning("Total isolate count is 0. Please enter at least one non-zero MIC count.")
        mic_distribution = {float(mic): 0.0 for mic in selected_mics}
    else:
        mic_distribution = {
            float(mic): float(st.session_state.mic_counts[mic]) / total_count
            for mic in selected_mics
        }

    st.sidebar.info(f"Total isolates: {total_count}")

    return mic_distribution, total_count