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
#include "core/ActionWithValue.h"
#include "core/ActionRegister.h"
#include "core/PlumedMain.h"
#include "tools/Vector.h"

namespace PLMD {
namespace bias {

class Constraint : public ActionAtomistic, public ActionWithValue {
private:
  std::vector<AtomNumber> atoms_;
  std::vector<double>     masses_;
  double                  totalMass_;
  Value*                  force2Val_;
  bool                    first;

public:
  explicit Constraint(const ActionOptions&ao);
  static void registerKeywords(Keywords&);
  bool actionHasForces() override {
    return true;
  }
  void calculate() override;
  void apply() override;
  unsigned getNumberOfDerivatives() override {
    plumed_merror("You should not call this function");
  };
};

PLUMED_REGISTER_ACTION(Constraint,"FIX_COM_FORCE")

void Constraint::registerKeywords(Keywords& keys) {
  Action::registerKeywords(keys);
  ActionAtomistic::registerKeywords(keys);
  ActionWithValue::registerKeywords(keys);

  keys.add("atoms","ATOMS",
           "the atom indices defining the group whose COM acceleration is constrained");
  keys.add("optional","TARGET",
           "Rx,Ry,Rz reference COM position (informational only, not used in the force)");
  keys.addOutputComponent("force2","default",
                          "squared magnitude of the total constraint force applied");
}

Constraint::Constraint(const ActionOptions&ao):
  Action(ao),
  ActionAtomistic(ao),
  ActionWithValue(ao),
  totalMass_(0.0),
  force2Val_(NULL),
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

  // Output component
  addComponentWithDerivatives("force2");
  componentIsNotPeriodic("force2");
  force2Val_=getPntrToComponent("force2");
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
  
  }

void Constraint::apply() {
  
  // Sum current forces on group
  Vector sumF(0.0,0.0,0.0);
  for(unsigned i=0;i<getNumberOfAtoms();++i) {
    std::pair<std::size_t,std::size_t> a = getValueIndices( AtomNumber::index(i));
    log.printf("FIX_COM_FORCE: atom=%u indices=(%zu,%zu)\n", atoms_[i], a.first, a.second);
    Vector f = getForce(a);
    log.printf("FIX_COM_FORCE: atom=%u force=(%g,%g,%g)\n", atoms_[i], f[0], f[1], f[2]);
    sumF+=f;
  }
  log.printf("FIX_COM_FORCE: sumF=(%g,%g,%g)\n", sumF[0], sumF[1], sumF[2]);

  Vector lambda=(-1.0/totalMass_)*sumF;
  log.printf("FIX_COM_FORCE: lambda=(%g,%g,%g)\n", lambda[0], lambda[1], lambda[2]);
  // Apply constraint forces Fc_i = m_i * lambda
  double force2=0.0;
  for(unsigned i=0;i<getNumberOfAtoms();++i) {
    double mi=masses_[i];
    Vector Fc=mi*lambda;
    std::pair<std::size_t,std::size_t> a = getValueIndices( getAbsoluteIndex(i) );
    addForce(a,Fc);
    force2+=Fc.modulo2();
  }
  force2Val_->set(force2);
}

} // namespace bias
} // namespace PLMD