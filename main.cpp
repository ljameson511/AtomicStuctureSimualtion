#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

// Define the differential equation function f(t, y)
double dydt(double t, double y) {
    return (t - y) / 2.0; // Example: dy/dt = (t - y) / 2
    // dP/dr  = () dQ/dr = P
}

// Function to perform one step of the Runge-Kutta-Fehlberg (4th/5th order) method
// Returns the new y value if the step is accepted, updates t and h as needed.
double rkf45_step(double& t, double& y, double& h, double atol, double rtol) {
    // Fehlberg coefficients (from Wikipedia/Numerical Recipes)
    const double a2 = 0.25, a3 = 0.375, a4 = 0.9375, a5 = 0.875, a6 = 0.5;
    const double b21 = 0.25;
    const double b31 = 0.09375, b32 = 0.28125;
    const double b41 = 0.8793103448275862, b42 = -3.283163155734341, b43 = 3.3208925624734617;
    const double b51 = 2.0324074074074074, b52 = -8.029850746268656, b53 = 6.784539151528612, b54 = -0.20588235294117646;
    const double b61 = -0.2962962962962963, b62 = 2.0, b63 = -1.3816377471281488, b64 = 0.0413357599951, b65 = -0.2777777777777778;
    const double c1 = 0.0, c2 = 0.25, c3 = 0.375, c4 = 0.9375, c5 = 0.875, c6 = 0.5;
    const double d1 = 0.2962962962962963, d2 = 0.0, d3 = 1.012962962962963, d4 = -2.2222222222222223, d5 = 1.9407407407407407, d6 = 0.0;
    const double e1 = 0.05925925925925926, e2 = 0.0, e3 = -0.4074074074074074, e4 = 0.962962962962963, e5 = -0.8796296296296296, e6 = 0.2648148148148148;

    double k1 = h * dydt(t, y);
    double k2 = h * dydt(t + a2 * h, y + b21 * k1);
    double k3 = h * dydt(t + a3 * h, y + b31 * k1 + b32 * k2);
    double k4 = h * dydt(t + a4 * h, y + b41 * k1 + b42 * k2 + b43 * k3);
    double k5 = h * dydt(t + a5 * h, y + b51 * k1 + b52 * k2 + b53 * k3 + b54 * k4);
    double k6 = h * dydt(t + a6 * h, y + b61 * k1 + b62 * k2 + b63 * k3 + b64 * k4 + b65 * k5);

    // 4th order estimate (y4) and 5th order estimate (y5)
    double y4 = y + d1 * k1 + d2 * k2 + d3 * k3 + d4 * k4 + d5 * k5 + d6 * k6;
    double y5 = y + e1 * k1 + e2 * k2 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6;

    // Error estimation (difference between 4th and 5th order)
    double error = std::abs(y5 - y4);
    double tolerance = atol + rtol * std::abs(y);

    // Step size control
    if (error <= tolerance) {
        // Step accepted, update t and y
        y = y5;
        t += h;
        // Increase step size for next iteration if error is very small
        h *= 1.2; 
    } else {
        // Step rejected, decrease step size
        h *= 0.8; 
    }
    return y;
}

int main() {
    /*
    the goal of module is to determine the engery eigenstates of an atomic structure
    given a starting value for E. from that it solves the radial shrodinger eq to 
    determine if E is a good fit by looking for continuites in the radial wavefunction. 
    */
    double t = 0.0;     // Initial time
    double y = 1.0;     // Initial condition y(0) = 1
    double h = 0.2;     // Initial step size
    double t_final = 2.0; // Final time
    double atol = 1e-6; // Absolute tolerance
    double rtol = 1e-6; // Relative tolerance

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "t = " << t << ", y = " << y << std::endl;

    while (t < t_final) {
        // Ensure the last step doesn't overshoot t_final
        if (t + h > t_final) {
            h = t_final - t;
        }
        rkf45_step(t, y, h, atol, rtol);
        std::cout << "t = " << t << ", y = " << y << ", h (next) = " << h << std::endl;
    }

    return 0;
}
