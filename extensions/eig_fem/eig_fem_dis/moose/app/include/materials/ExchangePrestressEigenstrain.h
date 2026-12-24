// fe_moose: eigenstrain equivalent to the pre-stress of the current exchange window (DdmExchange).
#pragma once

#include "ComputeEigenstrainBase.h"

class DdmExchange;

/**
 * eigenstrain = -C^-1 : p   so that   stress = C : eps + p.
 * p comes from the DdmExchange user object: 6 numbers per element (xx yy zz xy yz zx), or 6 per integration point when
 * the object holds more than 6 values per element (point q uses values 6 q .. 6 q + 5).
 * exchange_youngs_modulus / exchange_poissons_ratio (optional): the ISOTROPIC constants with which the sender made p from
 * its plastic strain (p = -C_iso : eps_p).  Then eigenstrain = -C_iso^-1 : p = eps_p whatever this material's own
 * (possibly anisotropic) elasticity tensor is.
 */
class ExchangePrestressEigenstrain : public ComputeEigenstrainBase
{
public:
  static InputParameters validParams();
  ExchangePrestressEigenstrain(const InputParameters & parameters);

protected:
  virtual void computeQpEigenstrain() override;

  const MaterialProperty<RankFourTensor> & _elasticity_tensor;
  const DdmExchange & _exchange;
  const Real _ex_E;
  const Real _ex_nu;
};
