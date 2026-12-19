"""Contextual moderation. Keep coefficients on the model scale."""
from common import INPUT, REGIONS, SHORT, pd, plt, save
from matrices import OUTCOMES, TITLES, INK, matrix

TERMS = ["int_female_GII","int_SES_income_ineq","int_education_edu_ineq","int_rural_urbanisation"]
HEADERS = ["Female share\n× GII", "SES × income\ninequality",
           "Education ×\neducation ineq.", "Rurality ×\nurbanisation"]
LIMITS = [1.5, 3, 3]


if __name__ == "__main__":
    table = pd.read_csv(INPUT / "moderation.csv")
    fig, axes = plt.subplots(1, 3, figsize=(21,8.2),layout="constrained")
    fig.get_layout_engine().set(wspace=.03)
    for j, outcome in enumerate(OUTCOMES):
        sub = table[table.outcome==outcome]
        def grid(field):
            return sub.pivot(index="scope",columns="term",values=field).loc[["Global"]+REGIONS, TERMS].to_numpy()
        matrix(axes[j], grid("coef"), grid("q_value"), ["Global"]+SHORT if j==0 else [""]*8,
               HEADERS, LIMITS[j], 2, TITLES[j], INK[j])
        axes[j].axhline(.5,color="#495966",lw=2)
    save(fig,"Figure 4")
