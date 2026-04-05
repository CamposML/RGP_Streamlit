import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt
import io


def format_regimen_label(regimen):
    dose = regimen["dose"]
    interval_h = regimen["interval_h"]
    infusion_time_h = regimen.get("infusion_time_h")

    if infusion_time_h is not None:
        return f"Dose: {dose} mg, Interval: {interval_h} h, Infusion: {infusion_time_h} h"

    return f"Dose: {dose} mg, Interval: {interval_h} h"


def render_pta_table(results, regimens, mic_list):
    mic_list_sorted = sorted(mic_list)
    pta_matrix = {}

    for mic in mic_list_sorted:
        row = {}
        for regimen in regimens:
            regimen_label = format_regimen_label(regimen)
            pta_val = next(
                (pta for reg, pta in results[mic] if reg == regimen),
                None
            )
            row[regimen_label] = round(pta_val, 2) if pta_val is not None else None
        pta_matrix[mic] = row

    df_pta = pd.DataFrame.from_dict(pta_matrix, orient="index")
    df_pta.index.name = "MIC (mg/L)"

    st.header("PTA Results")
    st.dataframe(df_pta, use_container_width=True)

    return df_pta


def render_cfr_table(cfr_results):
    cfr_data = [
        {
            "Regimen": format_regimen_label(item["regimen"]),
            "CFR (%)": round(item["cfr"], 2)
        }
        for item in cfr_results
    ]

    df_cfr = pd.DataFrame(cfr_data)

    st.header("CFR Results")
    st.dataframe(df_cfr, use_container_width=True)

    return df_cfr


def render_pta_plot(results, mic_list):
    mic_list_sorted = sorted(mic_list)

    st.header("PTA vs MIC Plot")
    fig = plt.figure(figsize=(10, 6))

    regimens = []
    for combos in results.values():
        for regimen, _pta in combos:
            if regimen not in regimens:
                regimens.append(regimen)

    for regimen in regimens:
        y_values = []
        for mic in mic_list_sorted:
            pta_val = next(
                (pta for reg, pta in results.get(mic, []) if reg == regimen),
                None
            )
            if pta_val is not None:
                y_values.append(pta_val)

        if len(y_values) == len(mic_list_sorted):
            plt.plot(mic_list_sorted, y_values, label=format_regimen_label(regimen))

    plt.xscale("log")
    plt.xticks(mic_list_sorted, [str(mic) for mic in mic_list_sorted], rotation=45)
    plt.minorticks_off()
    plt.xlabel("MIC Values (mg/L)")
    plt.ylabel("Percentage Achieved Target (%)")
    plt.title("Percentage of Subjects Achieving Target %fT>MIC")
    plt.axhline(y=95, color="red", linestyle="--", linewidth=1.5, label="95% Target")
    plt.grid(True, which="both", linestyle="--", linewidth=0.5)
    plt.legend()
    plt.tight_layout()

    st.pyplot(fig)


def render_cfr_plot(cfr_results):
    st.header("CFR Bar Chart")
    fig = plt.figure(figsize=(12, 6))

    regimens = [format_regimen_label(item["regimen"]) for item in cfr_results]
    cfr_values = [item["cfr"] for item in cfr_results]

    plt.bar(regimens, cfr_values)
    plt.xlabel("Regimens")
    plt.ylabel("CFR (%)")
    plt.title("Cumulative Fraction Response (CFR) by Regimen")
    plt.xticks(rotation=45, ha="right")
    plt.ylim(0, 100)
    plt.axhline(y=95, color="red", linestyle="--", linewidth=1.5, label="95% Target")
    plt.tight_layout()

    st.pyplot(fig)


def render_downloads(df_pta, df_cfr):
    st.header("Download Results")

    pta_csv = io.StringIO()
    df_pta.to_csv(pta_csv)
    st.download_button(
        "Download PTA CSV",
        data=pta_csv.getvalue(),
        file_name="pta_results_matrix.csv",
        mime="text/csv"
    )

    cfr_csv = io.StringIO()
    df_cfr.to_csv(cfr_csv, index=False)
    st.download_button(
        "Download CFR CSV",
        data=cfr_csv.getvalue(),
        file_name="cfr_results.csv",
        mime="text/csv"
    )