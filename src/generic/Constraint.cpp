/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   FIX_COM_FORCE - Constraint action for PLUMED v2.10

   Enforces zero COM acceleration for a group of atoms by
   adding constraint forces that cancel the net translational
   force on the group at each MD step.

   Algorithm (per step):
   1. Read forces on the group:  sumF = Σ_i F[i]
   2. Compute λ = - sumF / M  with  M = Σ_i m_i
   3. Apply Fc_i = m_i * λ  to each atom  (forces[atom] += Fc_i)

   Minimal plumed.dat example:
   ------------------------------------------------------------------
   fix: FIX_COM_FORCE ATOMS=1-3
   PRINT ARG=fix.force2 FILE=COLVAR STRIDE=1
   ------------------------------------------------------------------
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */

#include "core/ActionAtomistic.h"
#include "core/ActionPilot.h"
#include "core/ActionRegister.h"
#include "core/PlumedMain.h"
#include "core/ActionSet.h"
#include "tools/Vector.h"
#include "tools/Matrix.h"
#include "tools/AtomNumber.h"
#include "tools/Tools.h"
#include "core/PbcAction.h"
#include "tools/Pbc.h"

namespace PLMD {
namespace generic {

class Constraint :
  public ActionPilot,
  public ActionAtomistic {
  std::vector<AtomNumber> atoms_;
  std::vector<double>     masses_;
  double                  totalMass_;
  bool                    first;
public:
  explicit Constraint(const ActionOptions&ao);
  static void registerKeywords( Keywords& keys );
  bool actionHasForces() override {
    return true;
  }
  void calculate() override;
  void apply() override;
};

PLUMED_REGISTER_ACTION(Constraint,"FIX_COM_FORCE")

void Constraint::registerKeywords(Keywords& keys) {
  Action::registerKeywords(keys);
  ActionAtomistic::registerKeywords(keys);

  keys.add("atoms","ATOMS",
           "the atom indices defining the group whose COM acceleration is constrained");
  keys.add("optional","TARGET",
           "Rx,Ry,Rz reference COM position (informational only, not used in the force)");
  keys.add("compulsory","STRIDE","1","the frequency with which molecules are reassembled.  Unless you are completely certain about what you are doing leave this set equal to 1!");
  keys.addOutputComponent("force2","default",
                          "squared magnitude of the total constraint force applied");
}

Constraint::Constraint(const ActionOptions&ao):
  Action(ao),
  ActionPilot(ao),
  ActionAtomistic(ao),
  totalMass_(0.0),
  first(true)
{
  // Read atom group
  parseAtomList("ATOMS",atoms_);
  if(atoms_.empty()) {
    error("FIX_COM_FORCE: ATOMS must specify at least one atom");
  }

  // Optional TARGET (informational)
  std::vector<double> target;
  parseVector("TARGET",target);
  if(!target.empty() && target.size()!=3) {
    error("FIX_COM_FORCE: TARGET must have exactly 3 components (Rx,Ry,Rz)");
  }

  checkRead();

  // Request atoms
  requestAtoms(atoms_);

}

void Constraint::calculate() {
  // Log contents of atoms_ for debugging
  log.printf("FIX_COM_FORCE: atoms_.size()=%u\n", static_cast<unsigned>(atoms_.size()));
  // Cache masses and total mass using relative indices
  if(first){
    masses_.resize(atoms_.size());
    totalMass_ = 0.0;
    for (unsigned i = 0; i <getNumberOfAtoms(); ++i) {
      if(std::isnan(getMass(i))) {
          error(
            "You are trying to compute a CENTER or COM but masses are not known.\n"
            "        If you are using plumed driver, please use the --mc option"
          );
        }
      double mi = getMass(i);
      masses_[i] = mi;
      totalMass_ += mi;
      log.printf("FIX_COM_FORCE: local_index=%u mass=%g\n", i, mi);
    }
    first=false;
  }
  Vector sumF(0.0,0.0,0.0);
  for(unsigned i=0; i<getNumberOfAtoms(); i++) {
      std::pair<std::size_t,std::size_t> a = getValueIndices( AtomNumber::index(i));
      Vector ato=getGlobalPosition(a);
      log.printf("FIX_COM_FORCE: atom=%u indices=(%zu,%zu) position=(%g,%g,%g)\n", atoms_[i], a.first, a.second, ato[0], ato[1], ato[2]);
      Vector f = getForce(a);
      log.printf("FIX_COM_FORCE: atom=%u force=(%g,%g,%g)\n", atoms_[i], f[0], f[1], f[2]);
      sumF+=f;
    }
  }

void Constraint::apply() {
  Vector sumF(0.0,0.0,0.0);
  for(unsigned i=0; i<getNumberOfAtoms(); i++) {
      std::pair<std::size_t,std::size_t> a = getValueIndices( AtomNumber::index(i));
      Vector ato=getGlobalPosition(a);
      log.printf("FIX_COM_FORCE: atom=%u indices=(%zu,%zu) position=(%g,%g,%g)\n", atoms_[i], a.first, a.second, ato[0], ato[1], ato[2]);
      Vector f = getForce(a);
      log.printf("FIX_COM_FORCE: atom=%u force=(%g,%g,%g)\n", atoms_[i], f[0], f[1], f[2]);
      sumF+=f;
    }
  log.printf("FIX_COM_FORCE: sumF=(%g,%g,%g)\n", sumF[0], sumF[1], sumF[2]);
  
  Vector lambda=(-1.0/totalMass_)*sumF;
  log.printf("FIX_COM_FORCE: lambda=(%g,%g,%g)\n", lambda[0], lambda[1], lambda[2]);
  // Apply constraint forces Fc_i = m_i * lambda
  for(unsigned i=0;i<getNumberOfAtoms();++i) {
    double mi=masses_[i];
    Vector Fc=mi*lambda;
    std::pair<std::size_t,std::size_t> a = getValueIndices( getAbsoluteIndex(i) );
    addForce(a,Fc);
  }
}

} // namespace bias
} // namespace PLMD