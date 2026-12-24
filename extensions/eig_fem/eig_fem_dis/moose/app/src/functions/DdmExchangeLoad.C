#include "DdmExchangeLoad.h"

#include "DdmExchange.h"

registerMooseObject("DdmFeApp", DdmExchangeLoad);

InputParameters
DdmExchangeLoad::validParams()
{
  InputParameters params = Function::validParams();
  params.addClassDescription("Load value of the current exchange window, from DdmExchange");
  params.addRequiredParam<UserObjectName>("exchange", "The DdmExchange user object");
  params.addParam<unsigned int>("index", 0, "Which of the load values on the go-file line");
  return params;
}

DdmExchangeLoad::DdmExchangeLoad(const InputParameters & parameters)
  : Function(parameters),
    _exchange(nullptr),
    _index(getParam<unsigned int>("index"))
{
}

void
DdmExchangeLoad::initialSetup()
{
  _exchange = &getUserObject<DdmExchange>("exchange");
}

Real
DdmExchangeLoad::value(Real /*t*/, const Point & /*p*/) const
{
  return _exchange ? _exchange->load(_index) : 0.0;
}
