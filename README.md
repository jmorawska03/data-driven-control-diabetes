# Data-Driven and Learning-Based Control

A MATLAB-based control engineering project developed for a **Data- and Learning-Based Control** course. The project investigates data-driven control methods for blood glucose regulation and learning-based control of nonlinear systems.

## Overview

The project is divided into three main parts. The first part applies **Willems' Fundamental Lemma** to reconstruct and simulate system trajectories from previously collected data.

The second part focuses on **data-based controller design** for a simplified glucose-insulin model representing blood glucose regulation in a patient with type I diabetes. Several approaches are implemented and compared, including data-based state feedback, LMI-based stabilization, and data-based and model-based LQR controllers.

The final part implements **Gaussian-Process-Based Model Reference Adaptive Control (GP-MRAC)** for a nonlinear pendulum system, including reference tracking and model mismatch estimation using Gaussian processes.

## Technologies

* **Language:** MATLAB
* **Control Methods:** Willems' Fundamental Lemma, Data Informativity, LQR, GP-MRAC
* **Optimization:** YALMIP with SeDuMi
* **Visualization:** MATLAB plotting tools

## Key Features

* **Willems' Fundamental Lemma:** Reconstructs and simulates system trajectories using offline input-output data.
* **Persistent Excitation Analysis:** Checks whether collected input trajectories satisfy the required persistent excitation conditions.
* **Data-Based Stabilization:** Computes stabilizing state-feedback controllers directly from measured system data using an LMI-based approach.
* **LQR Control:** Implements both data-based and model-based LQR controllers and compares their performance.
* **Noise Analysis:** Investigates the influence of noisy state measurements on controller stability and performance.
* **Blood Glucose Regulation:** Simulates closed-loop blood glucose control using insulin injection and carbohydrate intake as control inputs.
* **GP-MRAC:** Implements Gaussian-process-based adaptive control for a nonlinear pendulum with partially unknown dynamics.
* **Nonlinear Reference Tracking:** Uses a Van der Pol oscillator as a reference system for evaluating the learning-based controller.

## Systems

### Glucose-Insulin System

A simplified linear model of the glucose-insulin feedback loop is used to investigate data-driven control.

The system state consists of:

```text
x = [g, I1, I2, D1, D2]^T
```

where `g` represents blood glucose concentration, `I1` and `I2` represent insulin compartments, and `D1` and `D2` represent carbohydrate compartments.

### Nonlinear Pendulum

The learning-based control part uses a nonlinear pendulum model:

```text
x1_dot = x2
x2_dot = -(g/l) * sin(x1) + u
```

with `l = 10 m` and `g = 9.81 m/s²`.

## Results

The complete simulation results, plots, controller analysis, and answers to all tasks are presented in the project report.

**[View the full report (report.pdf)](Report.pdf)**

## Setup and Execution

1. Install **MATLAB** and the required toolboxes.
2. Install **YALMIP** and **SeDuMi** for the LMI-based controller design.
3. Add the project directory and required toolboxes to the MATLAB path.
4. Run the MATLAB scripts corresponding to **Problem 1**, **Problem 2**, or **Problem 3**.

## Project Conclusions

The project demonstrates how system data can be used directly for **simulation, system analysis, and controller design** without requiring complete knowledge of the underlying system dynamics.

The experiments also investigate the limitations of these approaches, particularly in the presence of **measurement noise, imperfect models, and physically constrained control inputs**. The final part demonstrates how Gaussian processes can be incorporated into adaptive control to compensate for unknown nonlinear dynamics.

This project was developed as part of the **Data- and Learning-Based Control** course, Winter Term 2025/26.

