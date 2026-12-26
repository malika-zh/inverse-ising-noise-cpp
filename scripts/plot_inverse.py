from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

csv_path = Path("results/inverse_scan.csv")
out_dir = Path("results")
out_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(csv_path)

fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4), dpi=150)

for gamma_val, grp in df.groupby("gamma_assumed"):
    grp = grp.sort_values("noise_sigma")
    label = f"gamma_assumed={gamma_val:.2f}"
    axes[0].plot(grp["noise_sigma"], grp["j_err"], marker="o", linewidth=2, label=label)
    axes[1].plot(grp["noise_sigma"], grp["mse"], marker="s", linewidth=2, label=label)

axes[0].set_xlabel("Measurement noise sigma")
axes[0].set_ylabel("|J_hat - J_true|")
axes[0].set_title("Parameter Error vs Noise")
axes[0].grid(True, alpha=0.3)
axes[0].legend()

axes[1].set_xlabel("Measurement noise sigma")
axes[1].set_ylabel("Observable MSE")
axes[1].set_title("Fit Residual (MSE) vs Noise")
axes[1].set_yscale("log")
axes[1].grid(True, alpha=0.3)
axes[1].legend()

plt.tight_layout()
plt.savefig(out_dir / "inverse_recovery_scan.png")
print("Saved results/inverse_recovery_scan.png")