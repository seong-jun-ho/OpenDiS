// fe_moose: hourglass stabilisation for one-point-integrated HEX8 (stiffness form of Flanagan & Belytschko 1981).
#pragma once

#include "Kernel.h"

class DdmExchange;

/**
 * Element force on node a of displacement component i:
 *     f_ai = k * sum_alpha gamma_alpha,a * ( sum_b gamma_alpha,b * u_bi )
 * gamma_alpha (4 vectors) = hourglass base vectors made orthogonal to every linear displacement field on the element:
 *     gamma_alpha = Gamma_alpha - sum_j (Gamma_alpha . x_j) b_j ,   b_j = dN/dx_j at the centroid
 * k = coefficient * modulus * V * (b:b) / 3
 * A linear displacement field (uniform strain, rigid motion) gives no force, so the centroid stress is not touched.
 * One kernel per displacement variable; the components are not coupled.
 * (12/24/2026) Optional exchange + scale_index: k times the element's factor in DdmExchange (deleted elements).
 */
class HourglassStiffnessHex8 : public Kernel
{
public:
  static InputParameters validParams();
  HourglassStiffnessHex8(const InputParameters & parameters);

  virtual void computeResidual() override;
  virtual void computeJacobian() override;

protected:
  virtual Real computeQpResidual() override { return 0.0; }
  /// fills _gamma (4 x 8) and returns k for the current element
  Real elementVectors();

  const Real _coefficient;
  const Real _modulus;
  const DdmExchange * _exchange;
  const unsigned int _scale_index;
  Real _gamma[4][8];
};
