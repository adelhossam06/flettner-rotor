# Flettner Rotor (Magnus Effect)

Simulation and test-rig code for a spinning-cylinder (Flettner rotor) study.

## Contents

| File | Description |
|---|---|
| `flettner_simulation.m` | 2-D unsteady flow around a spinning cylinder (finite volume, vorticity/stream function, k-omega SST). No toolboxes needed. |
| `flettner_rig/flettner_rig.ino` | Arduino code for the rig: two HX711 load cells, I2C LCD, and an L298N motor driver. |

## Simulation

Run in MATLAB from this folder:

```matlab
flettner_simulation          % quick run: about 2 hours or less
flettner_simulation('full')  % fine grid: many hours
```

Spin ratios: 0, 1, 2, 3, 3.5. Cylinder diameter 0.06 m, air speed 10 m/s, Re = 40,000.
Plots and CSV files are saved to `flettner_results/`.

Note: each run clears the MATLAB workspace and replaces earlier output files.

## Test rig

Libraries: `HX711` and `LiquidCrystal_I2C`.

| Part | Arduino pins |
|---|---|
| Load cell 1 (DOUT, CLK) | 3, 2 |
| Load cell 2 (DOUT, CLK) | 6, 7 |
| L298N (IN1, IN2) | 4, 5 |
| LCD (I2C, address 0x27) | SDA, SCL |

The motor starts automatically after setup.

Serial commands (9600 baud):

- `1` / `2`: calibrate load cell 1 / 2 with a 200 g weight on it
- `c`: calibrate both (200 g on each)
- `t`: zero both
- `z` / `x`: zero load cell 1 / 2
