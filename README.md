# Introduction to Optimization

Four C++ programming assignments from the Introduction to Optimization course, covering linear programming, transportation planning, and numerical methods for functions of one variable.

## Task 1 — Simplex method

Maximize a linear objective `cᵀx` subject to `Ax ≤ b` and `x ≥ 0`. The two-phase simplex solver finds a feasible starting basis when needed, then pivots through the tableau to improve the objective. It prints the optimal variables and objective value when a finite solution exists. [Source](Prog%20Task%201%20Simplex%20Method.cpp)

## Task 2 — Interior-point method

Approximate the maximum of a linear objective subject to equality constraints, starting from a strictly positive feasible point. The affine-scaling method rescales the variables at each step and projects the objective direction so the step preserves the constraints. The program runs the method with step-size parameters of `0.5` and `0.9` and also prints a simplex result. [Source](Prog%20Task%202%20InteriorPoint.cpp)

## Task 3 — Transportation problem

Find a low-cost way to ship goods from sources to destinations while meeting demand and using the available supply. The program checks that total supply equals total demand, then builds initial shipping plans with three methods. The North-West Corner method fills routes from the top-left of the cost table. Vogel’s method uses the gap between the two cheapest routes in a row or column to decide where to allocate next. Russell’s method ranks routes by their costs relative to the row and column maxima. [Source](TransportationProblem/)

## Task 4 — Numerical methods for functions of one variable

- **Bisection** approximates a root of `x³ − 6x² + 11x − 6` by repeatedly halving an interval and keeping the half that brackets a root. [Source](Prog%20Task%204/Bisection%20Method%20for%20Root-Finding.cpp)
- **Golden-section search** minimizes `(x − 2)² + 3` over a given interval by comparing two points spaced according to the golden ratio and narrowing the interval. [Source](Prog%20Task%204/Golden%20Section%20Method%20for%20Unimodal%20Function%20Optimization.cpp)
- **Gradient ascent** maximizes `−x² + 4x + 1` by repeatedly adding the derivative multiplied by a user-supplied learning rate. [Source](Prog%20Task%204/Gradient%20Ascent%20Method%20for%20Maximizing%20a%20Function.cpp)
