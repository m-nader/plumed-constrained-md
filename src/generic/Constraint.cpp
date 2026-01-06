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
#include "core/DomainDecomposition.h"
#include "core/ActionToPutData.h"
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
  // EffectiveEnergyDrift-style helpers
  PbcAction*              pbc_action_;
  DomainDecomposition*    domains_;
  ActionToPutData*        posx_;
  ActionToPutData*        posy_;
  ActionToPutData*        posz_;
  std::vector<int>        gatindex_;
  std::vector<double>     xpositions_;
  std::vector<double>     ypositions_;
  std::vector<double>     zpositions_;
  std::vector<Vector>     positions_;
  std::vector<Vector>     forces_;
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
  first(true),
  pbc_action_(nullptr),
  domains_(nullptr),
  posx_(nullptr),
  posy_(nullptr),
  posz_(nullptr)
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

  // Setup PBC and domain decomposition similar to EffectiveEnergyDrift
  pbc_action_ = plumed.getActionSet().selectWithLabel<PbcAction*>("Box");
  {
    std::vector<DomainDecomposition*> ddact = plumed.getActionSet().select<DomainDecomposition*>();
    if(ddact.size()>1) {
      warning("FIX_COM_FORCE: found more than one domain decomposition; using the first");
    }
    if(ddact.empty()) {
      error("FIX_COM_FORCE: no DomainDecomposition action found");
    }
    domains_ = ddact[0];
  }

  // Find x/y/z providers
  std::vector<ActionToPutData*> inputs = plumed.getActionSet().select<ActionToPutData*>();
  for(const auto & pp : inputs) {
    if(pp->getRole()=="x") posx_ = pp;
    if(pp->getRole()=="y") posy_ = pp;
    if(pp->getRole()=="z") posz_ = pp;
  }
  plumed_assert(posx_ && posy_ && posz_);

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
  // Retrieve local/global mapping and forces like EffectiveEnergyDrift
  const std::vector<int>& gatindex = domains_->getGatindex();
  gatindex_ = gatindex;

  xpositions_.resize(gatindex.size());
  ypositions_.resize(gatindex.size());
  zpositions_.resize(gatindex.size());
  posx_->getLocalValues(xpositions_);
  posy_->getLocalValues(ypositions_);
  posz_->getLocalValues(zpositions_);

  positions_.resize(gatindex.size());
  forces_.resize(gatindex.size());
  for(unsigned i=0; i<gatindex.size(); ++i) {
    positions_[i][0] = xpositions_[i];
    positions_[i][1] = ypositions_[i];
    positions_[i][2] = zpositions_[i];
    forces_[i][0] = (posx_->copyOutput(0))->getForce(gatindex[i]);
    forces_[i][1] = (posy_->copyOutput(0))->getForce(gatindex[i]);
    forces_[i][2] = (posz_->copyOutput(0))->getForce(gatindex[i]);
  }

  Vector sumF(0.0,0.0,0.0);
  for(unsigned k=0; k<getNumberOfAtoms(); ++k) {
    AtomNumber an = getAbsoluteIndex(k);
    int serial = an.serial() - 1; // usually 1-based serial
    for(unsigned i=0; i<gatindex.size(); ++i) {
      if(gatindex[i]==serial) {
        Vector f = forces_[i];
        log.printf("FIX_COM_FORCE: atom=%u force=(%g,%g,%g)\n", atoms_[k], f[0], f[1], f[2]);
        sumF += f;
        break;
      }
    }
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

} // namespace generic
} // namespace PLMD