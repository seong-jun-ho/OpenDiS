#include "ExchangePrestressEigenstrain.h"

#include "DdmExchange.h"
#include "RankTwoTensor.h"
#include "RankFourTensor.h"

registerMooseObject("DdmFeApp", ExchangePrestressEigenstrain);

InputParameters
ExchangePrestressEigenstrain::validParams()
{
  InputParameters params = ComputeEigenstrainBase::validParams();
  params.addClassDescription("Eigenstrain of the per-element (or per-point) pre-stress handed over by DdmExchange");
  params.addRequiredParam<UserObjectName>("exchange", "The DdmExchange user object");
  params.addParam<Real>("exchange_youngs_modulus", -1.0, "Isotropic Young's modulus the sender used for the pre-stress (default: this material's tensor)");
  params.addParam<Real>("exchange_poissons_ratio", 0.0, "Poisson's ratio that goes with exchange_youngs_modulus");
  return params;
}

ExchangePrestressEigenstrain::ExchangePrestressEigenstrain(const InputParameters & parameters)
  : ComputeEigenstrainBase(parameters),
    _elasticity_tensor(getMaterialPropertyByName<RankFourTensor>(_base_name + "elasticity_tensor")),
    _exchange(getUserObject<DdmExchange>("exchange")),
    _ex_E(getParam<Real>("exchange_youngs_modulus")),
    _ex_nu(getParam<Real>("exchange_poissons_ratio"))
{
}

void
ExchangePrestressEigenstrain::computeQpEigenstrain()
{
  // values per element:  6 = one pre-stress for the element;  6 n (n > 1) = one per integration point in MOOSE's order;
  // 9 n (72 for HEX8 2x2x2) = n blocks of (x y z of the point, 6 values): the block whose point is nearest to this
  // integration point is used, so nothing depends on the order of the points.
  // (12/24/2026) 7 = one pre-stress for the element + its stiffness factor (ExchangeScaledElasticityTensor).
  const unsigned int nv = _exchange.valuesPerElement();
  unsigned int o = nv > 7 ? 6 * _qp : 0;
  if (nv == 72) // 8 blocks of 9 (HEX8, 2x2x2); 48 = 8 blocks of 6 in MOOSE's order
  {
    Real best = std::numeric_limits<Real>::max();
    for (unsigned int b = 0; b < nv / 9; ++b)
    {
      const Point p(_exchange.data(_current_elem, 9 * b), _exchange.data(_current_elem, 9 * b + 1),
                    _exchange.data(_current_elem, 9 * b + 2));
      const Real d = (p - _q_point[_qp]).norm_sq();
      if (d < best)
      {
        best = d;
        o = 9 * b + 3;
      }
    }
  }
  Real p[6];
  for (unsigned int i = 0; i < 6; ++i)
    p[i] = _exchange.data(_current_elem, o + i);
  RankTwoTensor pre(p[0], p[3], p[5], p[3], p[1], p[4], p[5], p[4], p[2]);
  if (_ex_E > 0.0)
  {
    RankTwoTensor eye(RankTwoTensor::initIdentity);
    _eigenstrain[_qp] = -((1.0 + _ex_nu) * pre - _ex_nu * pre.trace() * eye) / _ex_E;
  }
  else
    _eigenstrain[_qp] = -_elasticity_tensor[_qp].invSymm() * pre;
}
