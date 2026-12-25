// fe_moose: one MOOSE process for a whole coupled run -- every time step is one exchange window.
#pragma once

#include "GeneralUserObject.h"

/**
 * At the beginning of every time step (execute_on = TIMESTEP_BEGIN):
 *   1. step n > 1: writes <done_file> (the number of the finished step; its outputs are on disk by now),
 *   2. waits for <go_file>, written by the wrapper (ddm_static) when the next window's input is ready,
 *   3. reads it -- one line: the load values of this window, or the word "stop" -- and removes it,
 *   4. reads <prestress_file>: one row per element id, <values_per_element> numbers.
 * The step is then solved with these data (ExchangePrestressEigenstrain, DdmExchangeLoad).  Nothing of a window is kept
 * for the next one, so a window can be solved again with other input (K >= 2) simply by asking for another step.
 * While waiting, the process named by watch_pid is checked; when it is gone the run ends (no orphan MOOSE).
 * Several MPI processes: every process reads the pre-stress file itself; process 0 handles the go / done files.
 * Replicated mesh only.
 */
class DdmExchange : public GeneralUserObject
{
public:
  static InputParameters validParams();
  DdmExchange(const InputParameters & parameters);

  virtual void initialize() override {}
  virtual void execute() override;
  virtual void finalize() override {}

  /// value i of the row of this element (0 before the first window was read)
  Real data(const Elem * elem, unsigned int i) const
  {
    const std::size_t k = elem->id() * _nval + i;
    return k < _data.size() ? _data[k] : 0.0;
  }
  /// the same, or def before the first window was read (12/24/2026: element factors default to 1)
  Real dataOr(const Elem * elem, unsigned int i, Real def) const
  {
    const std::size_t k = elem->id() * _nval + i;
    return k < _data.size() ? _data[k] : def;
  }
  /// load value k of the current window
  Real load(unsigned int k) const { return k < _load.size() ? _load[k] : 0.0; }
  unsigned int valuesPerElement() const { return _nval; }

protected:
  const std::string _go_file;
  const std::string _done_file;
  const std::string _prestress_file;
  const unsigned int _nval;
  const int _watch_pid;
  const Real _poll;
  const bool _zero_guess;
  std::vector<Real> _data;
  std::vector<Real> _load;
};
