# WT Control

A Toolbox to help control different aspects of the 7x5ft WT at the University of Bristol.

Currently the following functionalities are implemented:
- Remote Overhead Balance Control
- Vertical Gust Vanes Control
- Gust Vane Calibration (flow angle from vane command)

## Remote Overhead Balance Control

Have a look at the [OHBControl](OHBControl) folder for the code and a detailed documentation.

## Vertical Gust Vanes Control

### Installation

### Usage

Please see the demo script in the example folder for the code to control the gust vanes.

## Gust Vane Calibration

The `wt.calib` package holds smoothed surfaces that predict the flow angle produced by the lateral gust vanes from the
vane command (one-minus-cosine gusts and von Karman turbulence, 15 to 40 m/s), for example
`wt.calib.vane1MC(f, A, V)` and `wt.calib.vaneTurbulence(A, V)`. See [tbx/+wt/+calib](tbx/+wt/+calib) for usage,
accuracy, valid ranges and the measurement data.
