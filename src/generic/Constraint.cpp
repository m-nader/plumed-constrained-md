/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2023 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "core/ActionAtomistic.h"
#include "core/ActionWithValue.h"
#include "core/ActionPilot.h"
#include "core/ActionRegister.h"
#include "tools/Vector.h"
#include "tools/AtomNumber.h"
#include <vector>
#include <string>

namespace PLMD {
namespace generic {

//+PLUMEDOC CONSTRAINT
/*

Constraint.cpp
New PLUMED Action to enforce a center-of-mass (COM) constraint by
applying constraint forces
  Fc_i = m_i * lambda,   with   lambda = - (sum_i F_i^phys) / M
so that the total force on the selected COM vanishes.

*/
//+ENDPLUMEDOC

class FixCOMForce:
  public ActionAtomistic,
  public ActionWithValue,
  public ActionPilot {
  std::vector<AtomNumber> atoms_;
  Value* valueForce2_;

public:
  explicit FixCOMForce(const ActionOptions&ao);
  static void registerKeywords(Keywords& keys);
  void calculate() override {}
  void apply() override;
  unsigned getNumberOfDerivatives() override { return 0; }
};

PLUMED_REGISTER_ACTION(FixCOMForce,"FIX_COM_FORCE")

void FixCOMForce::registerKeywords(Keywords& keys) {
  Action::registerKeywords(keys);
  ActionAtomistic::registerKeywords(keys);
  ActionWithValue::registerKeywords(keys);
  ActionPilot::registerKeywords(keys);
  keys.add("compulsory","STRIDE","1","the frequency with which the COM constraint is applied");
  keys.add("atoms","ATOMS","the atom indices whose center of mass is constrained");
  keys.add("optional","TARGET","target COM position (informational; the constraint removes net COM force)");
  keys.addOutputComponent("force2","default","the instantaneous value of the squared constraint force on this COM");
}

FixCOMForce::FixCOMForce(const ActionOptions&ao):
  Action(ao),
  ActionAtomistic(ao),
  ActionWithValue(ao),
  ActionPilot(ao),
  valueForce2_(nullptr) {

  parseAtomList("ATOMS",atoms_);
  if(atoms_.empty()) {
    error("FIX_COM_FORCE requires ATOMS keyword");
  }
  requestAtoms(atoms_);

  // We output a single scalar component: the squared norm of the
  // constraint forces that are applied on the selected atoms.
  addComponent("force2");
  componentIsNotPeriodic("force2");
  valueForce2_=getPntrToComponent("force2");

  // We will access and modify the global force array.
  allowToAccessGlobalForces();

  log.printf("  FIX_COM_FORCE will apply COM constraint forces to %zu atoms\n",atoms_.size());
  checkRead();
}

void FixCOMForce::apply() {
  const unsigned n=getNumberOfAtoms();
  if(n==0) return;

  // Compute masses and total mass for the selected atoms
  std::vector<double> masses(n);
  double totalMass=0.0;
  for(unsigned i=0; i<n; ++i) {
    masses[i]=getMass(i);
    totalMass+=masses[i];
  }
  if(totalMass<=0.0) {
    error("FIX_COM_FORCE: total mass <= 0");
  }
  for(unsigned i=0; i<n; ++i) {
    log.printf("FIX_COM_FORCE: local_index=%u mass=%g\n", i, masses[i]);
  }

  // Retrieve MD physical forces for local atoms and map them to our group
  std::vector<Vector> mdLocalForces;
  atoms.getLocalMDForces(mdLocalForces);
  const std::vector<int>& gatindex = atoms.getGatindex();

  // Sum physical MD forces on the constrained atoms
  Vector sumF(0.0,0.0,0.0);
  for(unsigned i=0; i<n; ++i) {
    const int g = getAbsoluteIndex(i).index();
    Vector Fphys(0.0,0.0,0.0);
    for(unsigned l=0; l<gatindex.size(); ++l) {
      if(gatindex[l]==g) {
        Fphys = mdLocalForces[l];
        break;
      }
    }
    log.printf("FIX_COM_FORCE: atom %u physical MD force = (%g,%g,%g)\n",
               i, Fphys[0], Fphys[1], Fphys[2]);
    // sumF += Fphys;
  }

  // lambda = - sumF / totalMass
  const double invM=-1.0/totalMass;
  Vector lambda=invM*sumF;

  // Apply constraint forces Fc_i = m_i * lambda
  double totf2=0.0;
  for(unsigned i=0; i<n; ++i) {
    AtomNumber an=getAbsoluteIndex(i);
    Vector &F(modifyGlobalForce(an));
    const Vector Fc=masses[i]*lambda;
    F+=Fc;
    totf2+=Fc[0]*Fc[0] + Fc[1]*Fc[1] + Fc[2]*Fc[2];
  }

  valueForce2_->set(totf2);
}

} // namespace generic
} // namespace PLMD