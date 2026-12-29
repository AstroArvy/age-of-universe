"""The two pencil-and-paper experiments in the film. Uses only Python 3."""

from math import isclose

KM_PER_MPC = 3.085677581491367e19
SECONDS_PER_GYR = 365.25 * 86400 * 1e9


def crossing_minutes(speeds, leg_km=20):
    if leg_km <= 0 or any(v <= 0 for v in speeds):
        raise ValueError("Distance and speed must be positive")
    return [60 * leg_km / v for v in speeds]


def rewind(distance_mpc, h0=70):
    """Time to zero separation in Gyr if today's recession speed stays fixed."""
    if distance_mpc <= 0 or h0 <= 0:
        raise ValueError("Use a positive distance and expansion rate")
    velocity = h0 * distance_mpc
    return distance_mpc * KM_PER_MPC / velocity / SECONDS_PER_GYR


if __name__ == "__main__":
    # One hundred million light-years and twice that distance.
    for d in (100, 200):
        mpc = d / 3.261563777
        print(f"{d:3} million ly   {70*mpc:7.1f} km/s   {rewind(mpc):.3f} Gyr")
    print("What changes if the speeds were different in the past?")
    speeds = [100, 60, 40, 120, 100]
    minutes = crossing_minutes(speeds)
    for v, t in zip(speeds, minutes):
        print(f"20 km at {v:3} km/h    {t:2.0f} min")
    assert isclose(sum(minutes), 84)
    print(
        f"Actual travel time {sum(minutes):.0f} min. The final speed alone would suggest 60 min."
    )
