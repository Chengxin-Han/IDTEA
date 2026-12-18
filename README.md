# IDTEA

This repository provides the MATLAB source code of the Imaginary Quadratic Field-Based Dual-Task Evolutionary Algorithm (IDTEA) proposed in the paper:

**A Dual-Task Evolutionary Optimization Algorithm With a Symbiotic Evolution Mechanism Based on Imaginary Quadratic Fields**

## Introduction

IDTEA is a dual-task evolutionary optimization algorithm based on the direct product of rings constructed over an imaginary quadratic field. It represents the solutions of two optimization tasks as a symbiotic entity and utilizes algebraic operations to enable information sharing and knowledge transfer between tasks.

IDTEA consists of three main operators:

- **CR-GSO:** Commutative Ring-based Global Search Operator.
- **OBL-GLS:** Opposition-Based Learning and Gaussian Local Search Operator.
- **DTSO:** Dual-Task Selection Operator.

## Requirements

- MATLAB
- [Multitask Optimization Platform (MToP)](https://github.com/intLyc/MTO-Platform)

## Usage

1. Download and install MToP.
2. Copy `IDTEA.m` into the `Algorithms` directory of MToP.
3. Launch MToP.
4. Select IDTEA and a dual-task single-objective optimization problem.
5. Configure the experimental parameters and run the algorithm.

## Parameter Settings

The default parameter settings of IDTEA are listed below.

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| pm | Evolution control parameter | 0.5 |
| pn | Local search control parameter | 0.005 |

The acceptance probability `pc` follows a fixed two-stage strategy:

- `pc = 0.2` when `FE < maxFE / 2`.
- `pc = 0.01` when `FE >= maxFE / 2`.

These values are fixed in the source code and require no additional configuration.

## Experimental Settings

| Setting | Value |
|---------|-------|
| Population size in MToP (Prob.N) | 50 |
| Maximum number of function evaluations (maxFE) | 100,000 |
| Number of independent runs | 30 |

**Note:** The actual population size of IDTEA is twice the population size specified in MToP, i.e., `NP = 2 × Prob.N = 100`.

## Benchmark Suites

IDTEA is evaluated on 19 dual-task benchmark instances from two evolutionary multitasking benchmark suites:

- **CEC2017:** 9 benchmark instances.
- **WCCI2020:** 10 benchmark instances.

All benchmark problems are available in MToP.
