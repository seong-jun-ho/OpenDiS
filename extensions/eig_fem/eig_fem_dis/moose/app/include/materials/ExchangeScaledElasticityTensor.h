// OpenDiS DDM, FE backend moose: isotropic elasticity times a per-element factor handed over by DdmExchange.  (12/24/2026)
#pragma once

#include "ComputeIsotropicElasticityTensor.h"

class DdmExchange;

/**
 * C = factor(element) * C_iso, factor = value <scale_index> of the element's row in DdmExchange
 * (1 before the first window is read).  The DDM wrapper puts 1 for a live element and a small number for an element
 * the damage UMAT has deleted (SDV34 = 0): Abaqus/Standard takes a deleted element out of the model, MOOSE keeps it
 * with almost no stiffness.
 */
class ExchangeScaledElasticityTensor : public ComputeIsotropicElasticityTensor
{
public:
  static InputParameters validParams();
  ExchangeScaledElasticityTensor(const InputParameters & parameters);

protected:
  virtual void computeQpElasticityTensor() override;

  const DdmExchange & _exchange;
  const unsigned int _index;
};
