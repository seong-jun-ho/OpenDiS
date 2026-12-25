#include "ExchangeScaledElasticityTensor.h"

#include "DdmExchange.h"

registerMooseObject("DdmFeApp", ExchangeScaledElasticityTensor);

InputParameters
ExchangeScaledElasticityTensor::validParams()
{
  InputParameters params = ComputeIsotropicElasticityTensor::validParams();
  params.addClassDescription("Isotropic elasticity tensor times a per-element factor from DdmExchange (element deletion)");
  params.addRequiredParam<UserObjectName>("exchange", "The DdmExchange user object");
  params.addRequiredParam<unsigned int>("scale_index", "Position of the factor in the element's row");
  return params;
}

ExchangeScaledElasticityTensor::ExchangeScaledElasticityTensor(const InputParameters & parameters)
  : ComputeIsotropicElasticityTensor(parameters),
    _exchange(getUserObject<DdmExchange>("exchange")),
    _index(getParam<unsigned int>("scale_index"))
{
  if (_index >= _exchange.valuesPerElement())
    mooseError("ExchangeScaledElasticityTensor: scale_index ", _index, " but DdmExchange has ",
               _exchange.valuesPerElement(), " values per element");
}

void
ExchangeScaledElasticityTensor::computeQpElasticityTensor()
{
  ComputeIsotropicElasticityTensor::computeQpElasticityTensor();
  _elasticity_tensor[_qp] *= _exchange.dataOr(_current_elem, _index, 1.0);
}
