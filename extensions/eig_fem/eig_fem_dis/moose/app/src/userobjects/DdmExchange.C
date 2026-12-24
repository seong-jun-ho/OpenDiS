#include "DdmExchange.h"

#include "FEProblemBase.h"
#include "MooseMesh.h"
#include "NonlinearSystemBase.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <thread>
#include <signal.h>
#include <sys/stat.h>

registerMooseObject("DdmFeApp", DdmExchange);

InputParameters
DdmExchange::validParams()
{
  InputParameters params = GeneralUserObject::validParams();
  params.addClassDescription("Waits for the DDM wrapper at every time step and reads the window's pre-stress and load");
  params.addParam<std::string>("go_file", "moose_go", "File the wrapper writes when the input of a window is ready");
  params.addParam<std::string>("done_file", "moose_done", "File written when the previous window is finished");
  params.addParam<std::string>("prestress_file", "moose_prestress.csv", "One row per element id");
  params.addParam<unsigned int>("values_per_element", 6, "Numbers per row (6 per integration point: xx yy zz xy yz zx)");
  params.addParam<int>("watch_pid", 0, "Process whose death ends the run (0: do not watch)");
  params.addParam<bool>("zero_initial_guess", true, "Start every window's solve from zero displacements");
  params.addParam<Real>("poll_interval", 0.002, "Seconds between looks at the go file");
  params.set<ExecFlagEnum>("execute_on") = EXEC_TIMESTEP_BEGIN;
  return params;
}

DdmExchange::DdmExchange(const InputParameters & parameters)
  : GeneralUserObject(parameters),
    _go_file(getParam<std::string>("go_file")),
    _done_file(getParam<std::string>("done_file")),
    _prestress_file(getParam<std::string>("prestress_file")),
    _nval(getParam<unsigned int>("values_per_element")),
    _watch_pid(getParam<int>("watch_pid")),
    _poll(getParam<Real>("poll_interval")),
    _zero_guess(getParam<bool>("zero_initial_guess"))
{
  if (_fe_problem.mesh().isDistributedMesh())
    mooseError("DdmExchange: needs a replicated mesh (every process indexes the table by element id)");
}

void
DdmExchange::execute()
{
  if (_t_step > 1 && processor_id() == 0)
  {
    const std::string tmp = _done_file + ".tmp";
    {
      std::ofstream f(tmp);
      f << _t_step - 1 << std::endl;
    }
    std::rename(tmp.c_str(), _done_file.c_str());
  }

  // Every window starts from a zero displacement guess, as a freshly started MOOSE does: the answer then does not
  // depend on the previous window, and asking for the same window twice is an ordinary solve (not one whose initial
  // residual is already at round-off, which the relative tolerance could never reduce).
  // (Done before waiting, so that it also holds for the step in which the run is told to stop.)
  if (_zero_guess)
  {
    auto & nl = _fe_problem.getNonlinearSystemBase(0);
    nl.solution().zero();
    nl.solution().close();
    nl.update();
  }

  // Every MPI process waits by itself (sleeping, no MPI call, so a waiting process uses no CPU), then they agree on what
  // they saw; process 0 reads the go file, removes it and hands the line to the others.
  struct stat sb;
  unsigned int n = 0;
  unsigned int gone = 0;
  while (stat(_go_file.c_str(), &sb) != 0)
  {
    std::this_thread::sleep_for(std::chrono::duration<Real>(_poll));
    if (_watch_pid > 0 && ++n % 100 == 0 && kill(_watch_pid, 0) != 0)
    {
      gone = 1;
      break;
    }
  }
  _communicator.max(gone);
  if (gone)
  {
    _console << "DdmExchange: process " << _watch_pid << " is gone -- ending the run" << std::endl;
    _fe_problem.terminateSolve();
    return;
  }

  std::string line;
  if (processor_id() == 0)
  {
    {
      std::ifstream f(_go_file);
      std::getline(f, line);
    }
    std::remove(_go_file.c_str());
  }
  _communicator.broadcast(line);
  if (line.find("stop") != std::string::npos)
  {
    _console << "DdmExchange: stop requested" << std::endl;
    _fe_problem.terminateSolve();
    return;
  }
  _load.clear();
  {
    std::istringstream is(line);
    Real v;
    while (is >> v)
      _load.push_back(v);
  }

  const std::size_t want = _fe_problem.mesh().nElem() * _nval;
  _data.assign(want, 0.0);
  std::ifstream f(_prestress_file);
  std::size_t k = 0;
  Real v;
  while (k < want && f >> v)
    _data[k++] = v;
  if (k != want)
    mooseError("DdmExchange: ", _prestress_file, " holds ", k, " numbers, expected ", want, " (", _nval, " per element)");
}
