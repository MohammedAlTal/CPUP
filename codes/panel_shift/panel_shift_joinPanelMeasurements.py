def join_panel_measurements(panels, qc):
    """Join both screens' technical results to the complete biological review table."""
    result = panels.copy()
    metrics = ["median_half_rho", "minimum_half_rho", "maximum_half_rho", "minimum_omit_one_rho",
               "most_influential_omission", "median_absolute_shift"]
    for name in ("norman", "wessels"):
        sub = qc.loc[qc.dataset.eq(name), ["program_id", *metrics]]
        result = result.merge(sub.rename(columns={k: f"{name}_{k}" for k in metrics}),
                              validate="one_to_one", on="program_id")
    return result
