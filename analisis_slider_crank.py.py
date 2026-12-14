import csv
from pathlib import Path

# Cuplikan data awal dari log simulasi (t = 0.0000 s.d 0.5000 s)
DATA_AWAL = [
    [0.0000, 11.46, 0.002906, 15.0000, -119.2748, 0.3269],
    [0.1000, 47.50, 0.004929, 69.5912, -3811.3775, 11.9352],
    [0.2000, 268.67, 0.005746, -81.3023, -3302.9662, 18.9907],
    [0.3000, 266.30, 0.005678, 31.3789, 1184.1900, 2.7955],
    [0.4000, 139.50, 0.003613, 72.5211, 900.3243, 9.5006],
    [0.5000, 280.07, 0.005927, 38.1228, -2471.3250, 4.3073],
]

KOLOM = [
    "t_s",
    "theta_mod360_deg",
    "I_eq_kg_m2",
    "omega_rad_s",
    "alpha_rad_s2",
    "T_rot_J",
]

CSV_FILE = Path("hasil_simulasi_slider_crank.csv")


def muat_atau_buat_csv() -> list[dict[str, float]]:
    """Membaca CSV jika sudah ada; jika belum, membuat CSV dari cuplikan data."""
    if CSV_FILE.exists():
        with CSV_FILE.open("r", newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            return [{k: float(v) for k, v in row.items()} for row in reader]

    with CSV_FILE.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(KOLOM)
        writer.writerows(DATA_AWAL)

    print(f"[Info] '{CSV_FILE}' belum ditemukan, dibuat dari cuplikan data awal.")
    return [dict(zip(KOLOM, baris)) for baris in DATA_AWAL]


def cetak_tabel(rows: list[dict[str, float]]) -> None:
    header = (
        f"{'t (s)':>7} | {'theta (deg)':>11} | {'I_eq (kg.m^2)':>13} | "
        f"{'omega (rad/s)':>13} | {'alpha (rad/s^2)':>15} | {'T_rot (J)':>10}"
    )
    print("\n" + header)
    print("-" * len(header))
    for r in rows:
        print(
            f"{r['t_s']:7.4f} | {r['theta_mod360_deg']:11.2f} | "
            f"{r['I_eq_kg_m2']:13.6f} | {r['omega_rad_s']:13.4f} | "
            f"{r['alpha_rad_s2']:15.4f} | {r['T_rot_J']:10.4f}"
        )


def cetak_statistik(rows: list[dict[str, float]]) -> None:
    print("\n=== RINGKASAN MIN / MAX / RATA-RATA ===")
    for col in KOLOM[1:]:
        vals = [r[col] for r in rows]
        print(
            f"{col:18s} -> min: {min(vals):10.4f} | "
            f"max: {max(vals):10.4f} | avg: {sum(vals)/len(vals):10.4f}"
        )


def bar_chart_terminal(rows: list[dict[str, float]], key: str = "T_rot_J", lebar: int = 35) -> None:
    """Grafik batang sederhana langsung di terminal."""
    vals = [r[key] for r in rows]
    max_abs = max(abs(v) for v in vals) or 1.0
    print(f"\n=== GRAFIK TERMINAL: {key} ===")
    for r in rows:
        v = r[key]
        panjang = int((abs(v) / max_abs) * lebar)
        tanda = "+" if v >= 0 else "-"
        bar = tanda * panjang
        print(f"t={r['t_s']:5.2f}s | {v:8.4f} | {bar}")


def main() -> None:
    rows = muat_atau_buat_csv()
    print(f"Total baris terbaca: {len(rows)}")
    cetak_tabel(rows)
    cetak_statistik(rows)
    bar_chart_terminal(rows, key="T_rot_J")


if __name__ == "__main__":
    main()