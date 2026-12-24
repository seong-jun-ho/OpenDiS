// fe_moose: a load value of the current exchange window (DdmExchange) as a Function, for boundary conditions.
#pragma once

#include "Function.h"

class DdmExchange;

class DdmExchangeLoad : public Function
{
public:
  static InputParameters validParams();
  DdmExchangeLoad(const InputParameters & parameters);

  using Function::value;
  virtual Real value(Real t, const Point & p) const override;
  /// functions are built before user objects: the DdmExchange is looked up here
  virtual void initialSetup() override;

protected:
  const DdmExchange * _exchange;
  const unsigned int _index;
};
