# Changes to the physics model of THERMINATOR 2 made with the help of a language model

*Period: 20 October – 8 December 2026, branch `coulomb-afterburner-fixes`. The changes were identified by the
`Co-Authored-By: Claude` trailer in the commit messages; commit hashes are given in brackets. Changes to the build
system, the job scripts at GSI and the plotting macros are left out.*

*The code snippets are taken from the version of 10 December 2026 (commit `1612579`). The file and the line numbers
are given above each snippet. Lines with debugging output are left out and marked `// ...`.*

---

## 0. The model in brief

THERMINATOR 2 is a Monte Carlo event generator for heavy-ion collisions based on the statistical (thermal) model.
Particles are emitted from a **freeze-out hypersurface** with momenta following the Cooper–Frye formula,

$$
E\,\frac{dN}{d^3p} \;=\; \int_\Sigma d\Sigma_\mu\, p^\mu \; f\!\left(\frac{p\cdot u(x)}{T}\right),
\qquad
f(x) = \frac{g_s}{(2\pi)^3}\,\frac{1}{\Upsilon^{-1} e^{x} \pm 1},
$$

where $u^\mu(x)$ is the four-velocity of the fluid, $T$ the temperature, $g_s = 2s+1$ the spin degeneracy and
$\Upsilon = \gamma_S^{\,n_s}\,e^{\mu/T}$ the fugacity, with $\mu = B\mu_B + I_3\mu_I + S\mu_S + C\mu_C$. Unstable
resonances then decay.

This fork uses the **Siemens–Rasmussen (SR)** freeze-out model for HADES (Au+Au at 1.23*A* GeV). The freeze-out
happens at a constant time $t = T_0$ (parameter $A = 0$) inside a spheroid of radius $R$. A point of the source is

$$
\vec x = r\left(\sqrt{1-\epsilon}\,\sin\theta\cos\phi,\;\sqrt{1-\epsilon}\,\sin\theta\sin\phi,\;\sqrt{1+\epsilon}\,\cos\theta\right),
\qquad 0 \le r \le R,
$$

and the flow velocity is Hubble-like with a deformation $\delta$:

$$
\vec v(r,\theta,\phi) = \tanh(Hr)\left(\sqrt{1-\delta}\,\sin\theta\cos\phi,\;\sqrt{1-\delta}\,\sin\theta\sin\phi,\;\sqrt{1+\delta}\,\cos\theta\right),
\qquad
|\vec v| = \tanh(Hr)\sqrt{1+\delta\cos 2\theta}.
$$

In the code the Monte Carlo integrand is evaluated at a randomly chosen point $(r,\theta,\phi)$ and momentum
$(p,\theta_p,\phi_p)$. The flow enters through its Lorentz factor and through $p\cdot u$:

**`build/src/Model_SR.cxx`, lines 132–136**
```cpp
    Float_t tVR = TanH(mH * R);

    // invariants
    double Lgamma     =  1.0/sqrt(1-(1+mDel*Cos(2*Theta))*tVR*tVR);
    double UdotP      = (Ep - P * tVR * kappau) * Lgamma;
```

Here `kappau` is the cosine between the momentum and the direction of the flow, scaled by the deformation. The
parameters $(H, \epsilon, \delta)$ are scanned on a grid. For each point, $R$ is tuned so that the source emits a
required number of primordial protons (`protons_req`).

After freeze-out, a **Coulomb afterburner** (`build/src/CoulombAfterburner.cxx`) propagates all charged particles in
their mutual electromagnetic field. The spectator nucleons are included as point charges, with the impact parameter
sampled from a Glauber Monte Carlo. The field of every charge is the **retarded Liénard–Wiechert field**. Units are
$c = 1$, and $k = e^2/(4\pi\varepsilon_0)$ with $k\,e^2 \approx 1.44$ MeV fm. A charge $q'$ seen at the point $\vec x$
at time $t$ acts from its position $\vec x'$ at the **retarded time** $t'$, defined by

$$
t - t' = |\vec x - \vec x'(t')| .
$$

With $\vec R = \vec x - \vec x'(t')$, $\vec v$ and $\vec a$ the velocity and acceleration of the source at $t'$, and
$\vec u = \hat R - \vec v$, the field is

$$
\vec E = \frac{k q' R}{(\vec R\cdot\vec u)^3}\Big[(1 - v^2)\,\vec u \;+\; (\vec R\cdot\vec a)\,\vec u \;-\; (\vec R\cdot\vec u)\,\vec a\Big],
\qquad
\vec B = \hat R\times\vec E,
\qquad
\vec F = q\left(\vec E + \vec v_{\text{test}}\times\vec B\right).
$$

The first term is the "velocity" (generalised Coulomb) field and the other two are the radiation field. In the code
the three terms are computed separately; $\vec v_\text{test}\times(\hat R\times\vec E)$ is expanded with the BAC–CAB
rule:

**`build/src/CoulombAfterburner.cxx`, lines 127–135 and 167–176**
```cpp
        // Lienard-Wiechert field of the other particle at its retarded position, velocity and acceleration
        Vec3<Length> vecR = tPartPos - tPartOtherPos;
        Length R = Mag(vecR);
        Vec3<Dimensionless> hatR = UnitVector(vecR);
        Vec3<Dimensionless> v = tPartOtherVel / c;
        Vec3<Dimensionless> u = hatR - v;
        Length Rdotu = Dot(vecR, u);
        Dimensionless Rdota = Dot(vecR, tPartOtherAcc) / square(c);
        Dimensionless v2 = Mag2(v);
        // ...
        // E = k q' R / (R.u)^3 [(1 - v^2) u + (R.a) u / c^2 - (R.u) a / c^2], force q E + q v x B with c B = hatR x E.
        // Within m_MinDistance of the source (in its rest frame), the field of a uniformly charged sphere: exact for
        // the uniformly moving source, and applied to the acceleration part as well
        Force tPrefactor = kCoulomb * tQ * tOtherQ * R / pow<3>(Rdotu) * FieldFactor(Rdotu / sqrt(1 - v2), m_MinDistance);
        Vec3<Force> tTermCoul = tPrefactor * (1 - v2) * u;
        Vec3<Force> tTermVelo = tPrefactor * Rdota * u;
        Vec3<Force> tTermAcce = tPrefactor * (-Rdotu) * tPartOtherAcc / square(c);
        Vec3<Force> tE = tTermCoul + tTermVelo + tTermAcce;
        // Using BAC-CAB rule for beta x (hatR x E)
        Vec3<Force> tTermMagn = hatR * Dot(tBeta, tE) - Dot(hatR, tBeta) * tE;
```

To evaluate these fields at any $t'$, the afterburner records the trajectory of every particle on a grid of time
steps $\Delta t$ (vectors `m_coordinates`, `m_velocities`, `m_accelerations`, indexed by the particle identifier `eid`).

---

## 1. Physics

### 1.1 Charges as uniformly charged spheres (`bf06a00`)

Point charges of opposite sign can fall into each other. In one event a $\pi^+\pi^-$ pair reached a distance of
$10^{-5}$ fm. No numerical scheme could follow that collapse, and the momenta grew to TeV, with velocities of $c$. A
pion is not a point, so the 1/r² law should not hold below about 1 fm in any case.

Below a distance $a$ (`CoulombMinDistance`, default 1 fm) each charge now has the field of a **uniformly charged
sphere**. The distance is measured in the rest frame of the source:

$$
\rho = \gamma\,(\vec R\cdot\vec u) = \frac{R - \vec R\cdot\vec v}{\sqrt{1-v^2}} .
$$

For a uniformly moving source this is exactly the distance in its rest frame. Inside the sphere the field and the
potential are multiplied by

$$
\vec E \;\to\; \vec E\cdot\left(\frac{\rho}{a}\right)^{3},
\qquad
\phi \;\to\; \phi\cdot\frac{\rho}{2a}\left(3 - \frac{\rho^2}{a^2}\right)
\qquad (\rho < a).
$$

In the rest frame this is the textbook result: the field grows linearly from the centre, $E = kq\rho/a^3$, and the
potential is $\phi = kq\,(3a^2-\rho^2)/(2a^3)$. The two factors are small functions:

**`build/src/CoulombAfterburner.cxx`, lines 32–44**
```cpp
double CoulombAfterburner::FieldFactor(Length aRho, Length aMinDistance)
{
    if (!(aRho < aMinDistance)) return 1.;
    double tX = (aRho / aMinDistance).numerical_value_in(one);
    return tX * tX * tX;
}

double CoulombAfterburner::PotentialFactor(Length aRho, Length aMinDistance)
{
    if (!(aRho < aMinDistance)) return 1.;
    double tX = (aRho / aMinDistance).numerical_value_in(one);
    return 0.5 * tX * (3 - tX * tX);
}
```

`FieldFactor` multiplies the prefactor of the whole Liénard–Wiechert field, including the acceleration part. Its
argument `Rdotu / sqrt(1 - v2)` is $\rho$ (line 170 in the snippet of Sect. 0). The same factor is applied to the
instantaneous field used for close encounters (Sect. 2.3). With $a = 0$ the model goes back to point charges.

After this change the problematic event has no errors, and close encounters need at most 4 sub-steps instead of the
maximum of 1024.

### 1.2 Interaction of decay products of the same resonance (`da378a5`)

The two daughters of a decay start at the same point. As classical point charges they would get arbitrarily large
kicks from each other's $1/r^2$ field. In 5 test events, 13 daughters got more than 50 MeV, up to 107 MeV. Physically,
the two daughters are not separate classical particles at distances comparable to the size of the hadron that
produced them.

Siblings now **do not interact** while their distance in the source's rest frame, $\rho$ above, is below
$d_\text{sib}$ (`CoulombSiblingMinDistance`, default 1 fm):

$$
\vec F_{ij} = 0 \quad\text{if } i, j \text{ have the same mother and } \rho_{ij} < d_\text{sib}.
$$

**`build/src/CoulombAfterburner.cxx`, lines 137–141**
```cpp
        // Short-distance cut-off between decay products of the same father. The distance is the one in the rest frame
        // of the source, gamma (R - R.v/c), the same for both of them.
        if (AreSiblings(*tPartIter, *tPartOtherIter) && Rdotu / sqrt(1 - v2) < m_SiblingMinDistance) {
            continue;
        }
```

After this, no sibling received more than 50 MeV, and the other kicks were unchanged. The earlier rule (no interaction
in the creation step) is kept, so that $d_\text{sib} = 0$ reproduces the old results.

### 1.3 Continuity of the field of decaying charges

A decay conserves charge. The field seen from outside should therefore not change abruptly when a resonance decays:
before the decay, the light cone of the observer has to meet the mother, and after it, the daughters. The function
`RetardedSource()` finds the retarded position, velocity and acceleration of a source, or returns `false` if the
source does not act at that moment.

- **Decayed particles acting from their creation point** (`1adf959`). The search for the retarded point (Sect. 2.2)
  returned the first point of the trajectory when it found no crossing of the light cone. A decayed mother therefore
  kept acting from where it was created, in addition to its daughters. It is now ignored once its decay lies inside the
  past light cone of the observer, and the daughters are ignored before their creation lies inside it.
- **A gap of one time step** (`c76a6e1`). The mother's trajectory was recorded up to the last step before the decay,
  the daughters' trajectories from the first step after it. For retarded times in between, no source was accepted, so
  the charge disappeared for one step. The mother is now extrapolated forwards to its decay time, and the daughters
  backwards to their creation time.

Both cases are handled at the beginning of `RetardedSource()`:

**`build/src/CoulombAfterburner.cxx`, lines 323–360**
```cpp
    if (tBestI + 1 == tSize && tBestInterval > Length::zero()) {
        bool tOtherExistsNow = (Int_t)m_FirstStepExists[tOtherEid] <= iStep && iStep <= (Int_t)m_LastStepExists[tOtherEid];
        const Vec3<Length> &tX0 = tTrajectory[tBestI].x;
        const Vec3<Speed> &tV0 = tVelocities[tBestI];
        Time tT0 = tTrajectory[tBestI].t;
        Time tTimeRet = NearestPreFreezeoutIntervalTime(tX0, tV0, tPos, tT0, tTime);
        if (!IsFinite(tTimeRet)) {
            return false;
        }
        if (!tOtherExistsNow && tTimeRet >= m_DecayTimes[tOtherEid]) {
            // The other particle decayed before the crossing, its field is taken over by its decay products
            return false;
        }
        tOtherPos = tX0 + tV0 * (tTimeRet - tT0);
        tOtherVel = tV0;
        tOtherAcc = tAccelerationAt(tTimeRet);
        tInfo.kind = kRetAfterLast;
        return true;
    }

    bool tIsPrimary = tPartOtherIter->pid == tPartOtherIter->fatherpid;
    // The whole trajectory of a decay product is outside the past light cone, the crossing would be before its first
    // point: extrapolate backwards to its creation, between the creation time and the first time step
    if (tBestI == 0 && tBestInterval < Length::zero() && !tIsPrimary) {
        const Vec3<Length> &tX0 = tTrajectory[0].x;
        const Vec3<Speed> &tV0 = tVelocities[0];
        Time tT0 = tTrajectory[0].t;
        Time tTimeRet = NearestPreFreezeoutIntervalTime(tX0, tV0, tPos, tT0, tTime);
        if (!IsFinite(tTimeRet) || tTimeRet < m_CreationTimes[tOtherEid]) {
            // The decay product is not created yet, as seen from (tPos, tTime)
            return false;
        }
        tOtherPos = tX0 + tV0 * (tTimeRet - tT0);
        tOtherVel = tV0;
        tOtherAcc = tAccelerationAt(tTimeRet);
        tInfo.kind = kRetDecayProductBefore;
        return true;
    }
```

The check is a decay into an *identical* charged daughter, which must change nothing. Before the fix the Rutherford
deflection was off by 0.43%; afterwards by $2\times10^{-6}$.

### 1.4 The field of the fireball before freeze-out (`042abdf`)

At early times the retarded point of a particle often lies *before* its freeze-out time $t_0$, when the particle did
not exist yet. Ignoring it there would violate charge conservation: the total charge seen by a test particle would
grow with time. So the charge is extrapolated backwards along a straight line,

$$
\vec x'(t') = \vec x_0 + \vec w\,(t' - t_0), \qquad t' < t_0 .
$$

For a straight line the retarded-time condition $(t - t')^2 = |\vec x - \vec x'(t')|^2$ is a quadratic equation in
$t'$, and the earlier root is the retarded time:

**`build/src/CoulombAfterburner.cxx`, lines 770–787 and 803–804**
```cpp
// Time t at which the straight line x(t) = X0 + V (t - T0) crosses the past light cone of the point (Y, U),
// c^2 (U - t)^2 = |Y - x(t)|^2. With D = Y - X0 + V T0 this is
// (c^2 - V^2) t^2 - 2 (c^2 U - V.D) t + c^2 U^2 - D^2 = 0, and the earlier of the two solutions is the retarded time.
// NaN if there is no solution.
Time CoulombAfterburner::NearestPreFreezeoutIntervalTime(const Vec3<Length> &tX0, const Vec3<Speed> &tV, const Vec3<Length> &tY,
                                                         Time tT0, Time tU, bool debug)
{
    const auto tC2 = pow<2>(1. * c);
    Vec3<Length> tD = tY - tX0 + tV * tT0;
    auto tA = tC2 - Mag2(tV);
    auto tB = -2. * (tC2 * tU - Dot(tV, tD));
    auto tC = tC2 * pow<2>(tU) - Mag2(tD);
    auto tDelta = pow<2>(tB) - 4. * tA * tC;
    if (tDelta < decltype(tDelta)::zero()) {
        return NaN<Time>();
    }
    Time t1 = (-tB - sqrt(tDelta)) / (2. * tA);
    Time t2 = (-tB + sqrt(tDelta)) / (2. * tA);
    // ...
    return t1 <= t2 ? t1 : t2;
}
```

Until now $\vec w$ was the particle's own velocity. This includes its thermal motion, which does not move the charge of
the fluid as a whole. Two optional alternatives were added (both off by default, so the results are unchanged):

1. `CoulombExtrapolateWithFlow`: $\vec w = \vec v_\text{flow}(\vec x_0)$, the SR flow velocity at the freeze-out
   point. To find it, the point is written as $\vec x_0 = r\,(\sqrt{1-\epsilon}\sin\theta\cos\phi,\dots)$, which gives
   $$
   r = \sqrt{\frac{x^2+y^2}{1-\epsilon} + \frac{z^2}{1+\epsilon}},\qquad
   \vec v_\text{flow} = \frac{\tanh(Hr)}{r}\left(\sqrt{\tfrac{1-\delta}{1-\epsilon}}\,x,\;\sqrt{\tfrac{1-\delta}{1-\epsilon}}\,y,\;\sqrt{\tfrac{1+\delta}{1+\epsilon}}\,z\right).
   $$
   The flow parameters are passed from the SR model to the afterburner (`SetFlowProfile`).

   **`build/src/CoulombAfterburner.cxx`, lines 570–587**
   ```cpp
   // Siemens-Rasmussen flow: at x = R (sqrt(1-eps) sin(theta) cos(phi), sqrt(1-eps) sin(theta) sin(phi),
   // sqrt(1+eps) cos(theta)) the velocity is tanh(H R) (sqrt(1-del) sin(theta) cos(phi), sqrt(1-del) sin(theta) sin(phi),
   // sqrt(1+del) cos(theta)) c, as in Model_SR::GetIntegrand
   Vec3<Speed> CoulombAfterburner::FlowVelocity(const Vec3<Length> &aX) const
   {
       const double tX = aX.x.numerical_value_in(inverse_gev_length);
       const double tY = aX.y.numerical_value_in(inverse_gev_length);
       const double tZ = aX.z.numerical_value_in(inverse_gev_length);
       const double tR = TMath::Sqrt((tX * tX + tY * tY) / (1 - m_FlowEpsilon) + tZ * tZ / (1 + m_FlowEpsilon));
       if (tR == 0) {
           return Vec3<Speed>();
       }
       const double tVR = TMath::TanH(m_FlowH * tR) / tR;
       const double tT = tVR * TMath::Sqrt((1 - m_FlowDelta) / (1 - m_FlowEpsilon));
       const double tL = tVR * TMath::Sqrt((1 + m_FlowDelta) / (1 + m_FlowEpsilon));
       return Vec3<Speed>(tT * tX * c, tT * tY * c, tL * tZ * c);
   }
   ```
2. `CoulombRestBeforeExpansion`: the charges are at rest before the expansion started, a time $D$
   (`CoulombExpansionDuration`, default 5 fm/c) before freeze-out:
   $$
   \vec x'(t') = \begin{cases} \vec x_0 + \vec w\,(t'-t_0), & t_0 - D \le t' < t_0,\\[2pt]
   \vec x_0 - \vec w\,D, & t' < t_0 - D, \end{cases}
   \qquad \vec v = \vec a = 0 \text{ in the second case.}
   $$
   The trajectory is time-like, so the light cone of the observer crosses it exactly once. For a charge at rest the
   retarded time is simply $t' = t - |\vec x - \vec x_\text{start}|$.

Both options sit in the branch of `RetardedSource()` for primary particles before freeze-out. The default behaviour
returns at line 397; the new code follows it:

**`build/src/CoulombAfterburner.cxx`, lines 393–424**
```cpp
        tOtherPos = tX0 + tIniV * (tTimePreFreeze - tZeroTime);
        tOtherVel = tIniV;
        tOtherAcc = Vec3<Acceleration>();
        if (tTimePreFreeze >= tZeroTime || tOtherIsSpectator || !(m_ExtrapolateWithFlow || m_RestBeforeExpansion)) {
            return true;
        }
        // ...
        const Vec3<Speed> tExtrapV = m_ExtrapolateWithFlow ? FlowVelocity(tX0) : tIniV;
        Time tTimeRet = tTimePreFreeze;
        if (m_ExtrapolateWithFlow) {
            tTimeRet = NearestPreFreezeoutIntervalTime(tX0, tExtrapV, tPos, tZeroTime, tTime);
            if (!IsFinite(tTimeRet)) {
                tInfo.kind = kRetNone;
                return false;
            }
        }
        tOtherPos = tX0 + tExtrapV * (tTimeRet - tZeroTime);
        tOtherVel = tExtrapV;
        // With m_RestBeforeExpansion the charge is at rest at its position at the start of the expansion,
        // m_ExpansionDuration before freeze-out: the crossing is then before that start, at the distance from there
        const Time tStartTime = tZeroTime - m_ExpansionDuration;
        if (m_RestBeforeExpansion && tTimeRet < tStartTime) {
            const Vec3<Length> tStartPos = tX0 + tExtrapV * (tStartTime - tZeroTime);
            tTimeRet = tTime - Mag(Vec3<Length>(tPos - tStartPos)) / c;
            tOtherPos = tStartPos;
            tOtherVel = Vec3<Speed>();
        }
        tInfo.depth = tZeroTime - tTimeRet;
```

Spectators always use their own velocity. To show how far back in time the extrapolations reach, new control
histograms were added (`a909786`; `tInfo.depth` above). The 99% quantile of the extrapolation depth is 9.6 fm/c by
default, 6.8 fm/c with the flow velocity, and 7.5 fm/c with flow and rest.

### 1.5 Resonance masses below the decay threshold (`f6f97dc`)

The mass of the $\Delta(1232)$ is sampled from a distribution that starts at 1.078 GeV, below the $n\pi$ threshold
$m_n + m_\pi = 1.0791$ GeV. That channel is the only decay of the $\Delta^-$ and one of the decays of the $\Delta^+$. The
decay channel was chosen by branching ratio only. For masses between 1.078 and 1.079 GeV, the two-body momentum

$$
p^* = \frac{\sqrt{\left[M^2-(m_1+m_2)^2\right]\left[M^2-(m_1-m_2)^2\right]}}{2M}
$$

was the square root of a negative number, and the daughters got NaN energies. About 1% of the events were affected,
because a single NaN particle made the whole Coulomb calculation NaN. Two fixes were made.

First, $\Delta$ masses below the lowest threshold of their channels are sampled again. The threshold is stored in the
particle type when the decay table is read:

**`build/src/Model.cxx`, lines 258–270**
```cpp
    if (Abs(pdg) == 2224 || Abs(pdg) == 2214 || Abs(pdg) == 2114 || Abs(pdg) == 1114) {
        TH1F *distr = p33();
        // The tabulated distribution starts at 1.078 GeV, below the threshold of n pi (1.0791 GeV), the only decay of
        // Delta-: redraw masses below the lowest decay threshold of the particle. The margin keeps the mass, which the
        // decay recomputes from single-precision momenta, safely above the threshold.
        const double tMargin = 1e-5; // GeV
        double tThreshold = aPartType->GetDecayThreshold() + tMargin;
        double m;
        do {
            m = distr->GetRandom();
        } while (aPartType->GetDecayThreshold() > 0.0 && m < tThreshold && tThreshold < distr->GetXaxis()->GetXmax());
        statWeight = distr->Interpolate(m);
        return m;
```

Second, the channel is chosen only among those open at the actual mass $M$ of the mother, with renormalised branching
ratios,

$$
P(i\,|\,M) = \frac{\mathrm{BR}_i\,\Theta(M - M_{\text{th},i})}{\sum_j \mathrm{BR}_j\,\Theta(M - M_{\text{th},j})} .
$$

The decayer marks the open channels:

**`build/src/ParticleDecayer.cxx`, lines 73–94**
```cpp
  // With a finite width the mass of the father can be below the threshold of some of its channels (sum of the
  // daughter masses): choose only among the channels open at its actual mass, computed like in the decays below
  double tPe, tPx, tPy, tPz;
  mFather->GetMomentum(&tPe, &tPx, &tPy, &tPz);
  double tMass = TMath::Sqrt(tPe*tPe - tPx*tPx - tPy*tPy - tPz*tPz);
  std::vector<bool> tOpen(tTable->GetChannelCount() + 1);
  bool tAnyOpen = false;
  for (int tIter=0; tIter<=tTable->GetChannelCount(); tIter++) {
    const DecayChannel *tChannel = tTable->GetDecayChannel(tIter);
    double tThreshold = mDB->GetParticleType(tChannel->GetParticle1())->GetMass();
    tThreshold += mDB->GetParticleType(tChannel->GetParticle2())->GetMass();
    if (tChannel->Is3Particle())
      tThreshold += mDB->GetParticleType(tChannel->GetParticle3())->GetMass();
    tOpen[tIter] = tThreshold < tMass;
    tAnyOpen = tAnyOpen || tOpen[tIter];
  }

  tProb = mRandom->Rndm();
  if (!tAnyOpen) {
    PRINT_MESSAGE("<ParticleDecayer::DecayParticle>\tNo decay channel of " << mTypeF->GetName() << " open at mass " << tMass << ", not decaying");
    return;
  }
```

and the decay table chooses among them with the renormalised probabilities:

**`build/src/DecayTable.cxx`, lines 113–133**
```cpp
int DecayTable::ChooseDecayChannel(double aProb, const std::vector<bool> &aOpen)
{
  double tSumOpen = 0.0;
  for (unsigned long tIter=0; tIter<mDecayChannels.size(); tIter++)
    if (aOpen[tIter])
      tSumOpen += mDecayChannels[tIter].GetBranchingRatio();
  if (tSumOpen <= 0.0)
    return -1;

  double tCurRatio = 0.0;
  int tLastOpen = -1;
  for (unsigned long tIter=0; tIter<mDecayChannels.size(); tIter++) {
    if (!aOpen[tIter])
      continue;
    tCurRatio += mDecayChannels[tIter].GetBranchingRatio() / tSumOpen;
    tLastOpen = tIter;
    if (aProb <= tCurRatio)
      return tIter;
  }
  return tLastOpen;
}
```

(The variant `ChooseDecayChannelOrNot`, lines 138–161, used when the branching ratios need not add up to 1, keeps the
total decay probability and shares it among the open channels in the same proportions.)

### 1.6 The causality limit of the SR model (`d39beaf`, `0c055b9`)

Along the longer axis of the deformation the flow speed is $\sqrt{1+|\delta|}\,\tanh(Hr)$. It reaches the speed of
light at

$$
R_\text{max} = \frac{1}{H}\,\operatorname{artanh}\frac{1}{\sqrt{1+|\delta|}} .
$$

**`build/src/Model_SR.cxx`, lines 163–168**
```cpp
    double Model_SR::GetMaxR() const
    {
        double tMaxStretch = 1 + Abs(mDel);
        if (mH <= 0 || tMaxStretch <= 1) return Infinity();
        return ATanH(1 / Sqrt(tMaxStretch)) / mH;
    }
```

For $R > R_\text{max}$ the square root in `Lgamma` (Sect. 0) has a negative argument, so the integrand and the
multiplicities are NaN and the events are nearly empty. This happens when a large radius is needed to reach
`protons_req`, for example at low freeze-out temperatures.

- The radius is now kept below $R_\text{max}$. If the required number of protons is not reached even there, the program
  stops with a clear message (exit code 3) instead of producing NaN; see `AdjustRadius` in Sect. 2.5.
- A new program, **`therm2_srlimit`**, finds the forbidden part of the $(H,\delta)$ plane for given thermodynamic
  parameters. It uses the fact that for $A = 0$ the momentum integral of the Cooper–Frye integrand at a point is
  simply $\gamma n_0$, where $n_0$ is the density in the rest frame of the fluid and $\gamma$ its Lorentz factor:
  $$
  \int d^3p\; f(p\cdot u) = u^0 n_0 = \gamma\,n_0 .
  $$
  The proton yield of a source of radius $R$ is then a two-dimensional integral,
  $$
  N(R) = (1-\epsilon)\sqrt{1+\epsilon}\;n_0\,2\pi\int_0^R r^2\,dr\int_0^\pi \frac{\sin\theta\,d\theta}{\sqrt{1-(1+\delta\cos2\theta)\tanh^2(Hr)}} .
  $$
  At $R_\text{max}$ the Lorentz factor diverges only at one angle, where the integral stays finite. The yield therefore
  has an upper bound $N(R_\text{max})$. Substituting $x = Hr$ shows that this bound scales as $H^{-3}$, which gives the
  critical value of $H$ directly:
  $$
  H_c(\delta) = \left[\frac{(1-\epsilon)\sqrt{1+\epsilon}\;2\pi n_0}{N_\text{req}}\int_0^{x_\text{max}}\! x^2 dx\int_0^\pi \frac{\sin\theta\, d\theta}{\sqrt{1-(1+\delta\cos 2\theta)\tanh^2 x}}\right]^{1/3},
  \qquad x_\text{max} = \operatorname{artanh}\frac{1}{\sqrt{1+|\delta|}} .
  $$
  In the program, `Integral(X, δ)` is the double integral up to $x = X$ (midpoint rule, which avoids the integrable
  singularity at $x_\text{max}$), and `Factor()` the prefactor:

  **`build/src/therm2_srlimit.cxx`, lines 107–135**
  ```cpp
      // int_0^aX x^2 AngularIntegral(x) dx: the multiplicity is (1 - eps) sqrt(1 + eps) n_0 2 pi Integral(H R) / H^3
      double Integral(double aX, double aDelta)
      {
          const int kN = 1000;
          double tSum = 0;
          for (int i = 0; i < kN; i++) {
              double tX = (i + 0.5) * aX / kN;
              tSum += tX * tX * AngularIntegral(tX, aDelta);
          }
          return tSum * aX / kN;
      }

      struct Source {
          double n0;         // rest-frame density [GeV^3]
          double eps;
          double Factor() const { return (1 - eps) * Sqrt(1 + eps) * n0 * 2 * Pi(); }
          // Multiplicity in a source of radius aR [GeV^-1]
          double N(double aR, double aH, double aDelta) const
          {
              if (aH == 0) return Factor() * 2 * aR * aR * aR / 3;
              return Factor() * Integral(aH * aR, aDelta) / (aH * aH * aH);
          }
          // Largest H [GeV] at which aNReq is reached below the speed of light: infinite for delta = 0
          double HC(double aDelta, double aNReq) const
          {
              if (aDelta == 0) return Infinity();
              return Power(Factor() * Integral(MaxX(aDelta), aDelta) / aNReq, 1. / 3);
          }
      };
  ```
  The density $n_0$ is computed with the generator's own `Thermodynamics` class, so the chemical potentials are read
  exactly as in the SR model. For $\delta = 0$ there is no limit. For Ag+Ag ($T = 76.5$ MeV, $N_\text{req} = 58$) one
  finds, for example, $H_c = 0.024$ GeV at $\delta = 0.8$ and $0.033$ GeV at $\delta = \pm0.4$. The program agrees with
  the event generator, within the latter's statistical error, on both sides of the boundary.

---

## 2. Numerical scheme

### 2.1 Time integration of the afterburner (`1adf959`, `2474d79`)

The equations of motion $d\vec p/dt = \vec F$, $d\vec x/dt = \vec v = \vec p/E$ are integrated with the **velocity
Verlet** scheme. It is second order in $\Delta t$ and, for conservative forces, symplectic, so energy errors stay
bounded instead of drifting. In relativistic form:

$$
\vec a_n = \frac{\vec F_n - \vec v_n(\vec v_n\cdot\vec F_n)}{E_n},\qquad
\vec x_{n+1} = \vec x_n + \vec v_n\,\Delta t + \tfrac12\,\vec a_n\,\Delta t^2,\qquad
\vec p_{n+1} = \vec p_n + \tfrac12\left(\vec F_n + \vec F_{n+1}\right)\Delta t .
$$

The acceleration formula follows from $\vec F = d(\gamma m\vec v)/dt$. In the code, the position update reads:

**`build/src/CoulombAfterburner.cxx`, lines 1383–1394**
```cpp
            const Vec3<Force> &tForceTotal = tTotalForces[tPartIter->eid];
            Vec3<Speed> tV = VelocityOf(*tPartIter);
            CoulombUnits::Energy tE = EnergyOf(*tPartIter);
            // Relativistic acceleration dv/dt = (F - v (v.F) / c^2) c^2 / E
            Vec3<Acceleration> tAcc = (tForceTotal - tV * Dot(tV, tForceTotal) / square(c)) * square(c) / tE;
            Vec3<Length> tPartPos = PositionOf(*tPartIter) + tV * m_StepSize + 0.5 * tAcc * pow<2>(m_StepSize);
            // ...
            SetSpaceTime(*tPartIter, tCurrentTime + m_StepSize, tPartPos);
```

The implementation differed from the scheme in several ways, which were corrected:

- the term $\tfrac12\vec a_n\Delta t^2$ was discarded by a stray semicolon, and the non-relativistic acceleration was used;
- the momentum update did not use the average of $\vec F_n$ and $\vec F_{n+1}$;
- $\vec F_{n+1}$ was not evaluated at $t_{n+1}$, and the force reused in the next step was the one from two half-steps
  earlier instead of the last one. The reuse is correct now: $\vec F_{n+1}$ of one step is $\vec F_n$ of the next.

  **`build/src/CoulombAfterburner.cxx`, lines 1356–1366**
  ```cpp
              // Reuse the force at the new position from the previous step, unless the particle has just been created,
              // or it is in a close pair in this or the previous step (the close pairs left out of the force differ)
              Int_t tQ = tPartIter->GetParticleType()->GetCharge();
              if (tQ != 0 && iStep >= m_FirstStepExists[tPartIter->eid] && iStep <= m_LastStepExists[tPartIter->eid])
              {
                  if (tTotalForcesLast != NULL && iStep != m_FirstStepExists[tPartIter->eid]
                      && !tClose[tPartIter->eid] && !tCloseLast[tPartIter->eid]) {
                      tForceTotal = tTotalForcesLast[tPartIter->eid];
                  } else {
                      tForceTotal = CalculateTotalForce(tPartIter, tParticles, tBestIs, tCurrentTime, iStep);
                  }
  ```
- particles moved before their creation time. They are now propagated freely from their creation to their first time
  step:

  **`build/src/CoulombAfterburner.cxx`, lines 1311–1316**
  ```cpp
                  if (iStep == m_FirstStepExists[tPartIter->eid])
                  {
                      // Propagate freely from the creation time to the first time step
                      SetSpaceTime(*tPartIter, tCurrentTime,
                                   PositionOf(*tPartIter) + VelocityOf(*tPartIter) * (tCurrentTime - TimeOf(*tPartIter)));
                  }
  ```
  At the end of the event their original freeze-out space-time coordinates are restored, because the afterburner is
  meant to change only the momenta (lines 1597–1602).

**The magnetic force** depends on the velocity *after* the step, $\vec v_{n+1}$, which in turn depends on
$\vec F_{n+1}$. It was evaluated with $\vec v_n$, which makes the scheme first order for the magnetic part. In a pair
boosted to $\beta = 0.9$, the error in $\Delta p_z$ halved with every halving of $\Delta t$. Now a prediction step is
used:

$$
\vec p^{\,*} = \vec p_n + \tfrac12\big(\vec F_n + \tilde{\vec F}_{n+1}\big)\Delta t,\qquad
\vec F_{n+1} = \tilde{\vec F}_{n+1} + (\vec v^{\,*} - \vec v_n)\times q\vec B_{n+1},
$$

where $\tilde{\vec F}_{n+1}$ is the force computed with $\vec v_n$. `CalculateTotalForce` also returns $q\vec B$
(`tMagneticForcesNew`), so the correction costs no second loop over pairs:

**`build/src/CoulombAfterburner.cxx`, lines 1420–1438**
```cpp
        // Update momenta p_{n+1} = p_n + (F_n + F_{n+1}) dt / 2, using average force from old and new position.
        // F_{n+1} contains the magnetic force with v_{n+1}, which depends on p_{n+1}: it is calculated with the
        // velocity predicted with v_n in F_{n+1}, which makes the error of the magnetic force second order.
        tPartIter = tParticles->begin();
        for (; tPartIter != tParticles->end(); ++tPartIter)
        {
            if (iStep < m_FirstStepExists[tPartIter->eid] || iStep > m_LastStepExists[tPartIter->eid])
                continue;

            // Momentum after the half kick with the force at the old position. For close groups, this kick and the
            // forces within the group are already in the momentum (IntegrateCloseGroup)
            Vec3<Momentum> tPartMomHalf = MomentumOf(*tPartIter);
            if (!tClose[tPartIter->eid]) {
                tPartMomHalf += 0.5 * tTotalForces[tPartIter->eid] * m_StepSize;
            }
            Vec3<Force> &tForceNew = tTotalForcesNew[tPartIter->eid];
            Vec3<Momentum> tPartMomPred = tPartMomHalf + 0.5 * tForceNew * m_StepSize;
            Vec3<Speed> tVPred = VelocityOf(tPartMomPred, EnergyOf(MassOf(*tPartIter), tPartMomPred));
            tForceNew += Cross((tVPred - VelocityOf(*tPartIter)) / c, tMagneticForcesNew[tPartIter->eid]);
```

In the boosted-pair test the error became independent of $\Delta t$, at the level of single-precision rounding.

### 2.2 Finding the retarded point on the recorded trajectory (`1adf959`, `29ca9d3`)

The retarded point is where the invariant interval between the observer $(t,\vec x)$ and the recorded trajectory
changes sign:

$$
s_k = (t - t_k)^2 - |\vec x - \vec x_k|^2, \qquad s_k \ge 0 \;\text{(inside the past light cone)},\quad s_{k+1} < 0 .
$$

`NearestInterval` looks for that sign change, starting from the index found for the same pair in the previous step
(the retarded point moves forward smoothly, so only a few points need to be checked):

**`build/src/CoulombAfterburner.cxx`, lines 733–762**
```cpp
    auto tIsTimeLikePast = [&](long j) {
        return tTrajectory[j].t <= tTime && Interval(tPos, tTime, tTrajectory[j]) >= Area::zero();
    };
    long i = (long)tLastBestI < tSize ? (long)tLastBestI : tSize - 1;
    long tLastTimeLike; // -1 if none
    if (tIsTimeLikePast(i)) {
        tLastTimeLike = i;
        while (tLastTimeLike + 1 < tSize && tIsTimeLikePast(tLastTimeLike + 1)) {
            ++tLastTimeLike;
        }
    } else {
        tLastTimeLike = i - 1;
        while (tLastTimeLike >= 0 && !tIsTimeLikePast(tLastTimeLike)) {
            --tLastTimeLike;
        }
    }
    long tFirstSpaceLike = tLastTimeLike + 1; // tSize if none

    long tBestI;
    if (tLastTimeLike < 0) {
        tBestI = 0;
    } else if (tFirstSpaceLike >= tSize) {
        tBestI = tSize - 1;
    } else {
        Area tIntervalTimeLike  = Interval(tPos, tTime, tTrajectory[tLastTimeLike]);
        Area tIntervalSpaceLike = Interval(tPos, tTime, tTrajectory[tFirstSpaceLike]);
        tBestI = abs(tIntervalTimeLike) <= abs(tIntervalSpaceLike) ? tLastTimeLike : tFirstSpaceLike;
    }
    Area tInterval = Interval(tPos, tTime, tTrajectory[tBestI]);
    tBestInterval = (tInterval >= Area::zero() ? 1. : -1.) * Length(sqrt(abs(tInterval)));
```

The two edge cases are now reported explicitly: index 0 with a negative interval (the whole trajectory is outside the
light cone) and the last index with a positive one (the whole trajectory is inside). They are handled in Sect. 1.3. The
old version returned index 0 in both cases and could wrap around an unsigned index.

Between the two recorded points, the light-cone condition is solved exactly on the straight line through the later
point $k$ with its velocity, using the quadratic equation of Sect. 1.4. The velocity of the source is interpolated
linearly between the two points:

**`build/src/CoulombAfterburner.cxx`, lines 428–442**
```cpp
        unsigned long tZeroI = (tBestInterval >= Length::zero() && tBestI + 1 < tSize) ? tBestI + 1 : tBestI;
        if (tZeroI == 0) {
            return true;
        }
        Time tZeroTime = tTrajectory[tZeroI].t;
        const Vec3<Length> &tX0 = tTrajectory[tZeroI].x;
        const Vec3<Speed> &tZeroV = tVelocities[tZeroI];
        Time tTimeBest = NearestPreFreezeoutIntervalTime(tX0, tZeroV, tPos, tZeroTime, tTime);
        if (IsFinite(tTimeBest)) {
            tOtherPos = tX0 + tZeroV * (tTimeBest - tZeroTime);
            // Weight of point tZeroI: 0 at its predecessor, 1 at tZeroI itself
            double tInterpolatingWeight = ((tTimeBest - tZeroTime + m_StepSize) / m_StepSize).numerical_value_in(one);
            tInterpolatingWeight = TMath::Max(0., TMath::Min(1., tInterpolatingWeight));
            tOtherVel = tZeroV * tInterpolatingWeight + tVelocities[tZeroI-1] * (1-tInterpolatingWeight);
            tOtherAcc = tAccelerationAt(tTimeBest);
```

Before the fix, the interpolation weight had the wrong sign: it *extrapolated* by one or two steps, which could even
give $|\vec v| \ge 1$. It is now also clamped to $[0,1]$.

**Accelerations on the half-step grid** (`29ca9d3`). Accelerations are recorded as backward differences,

$$
\vec a_{k-1/2} = \frac{\vec v_k - \vec v_{k-1}}{\Delta t},
$$

**`build/src/CoulombAfterburner.cxx`, lines 1331–1333**
```cpp
                        const Vec3<Speed> &tV1 = m_velocities[tPartIter->eid][iStep - m_FirstStepExists[tPartIter->eid] - 1];
                        const Vec3<Speed> &tV2 = m_velocities[tPartIter->eid][iStep - m_FirstStepExists[tPartIter->eid]];
                        m_accelerations[tPartIter->eid].push_back((tV2 - tV1) / m_StepSize);
```

These values belong to the time $t_k - \Delta t/2$, but they were interpolated as if they belonged to $t_k$. They are
now interpolated on the grid shifted by half a step; note the `+ 0.5` in the index:

**`build/src/CoulombAfterburner.cxx`, lines 307–318**
```cpp
    // Accelerations are backward differences of the velocities, a_k = (v_k - v_{k-1}) / dt, so they belong to the
    // middle of the time step, t_k - dt/2: interpolate linearly between these midpoints. a_0 is not used, it is set
    // to 0 at the first step, when there is no previous velocity.
    auto tAccelerationAt = [&](Time aT) {
        if (tSize < 2) return Vec3<Acceleration>();
        double tK = ((aT - tTrajectory[0].t) / m_StepSize).numerical_value_in(one) + 0.5;
        if (tK <= 1) return tAccelerations[1];
        if (tK >= tSize - 1) return tAccelerations[tSize - 1];
        long k = (long)TMath::Floor(tK);
        double w = tK - k;
        return Vec3<Acceleration>((1 - w) * tAccelerations[k] + w * tAccelerations[k + 1]);
    };
```

Test case: a charge in hyperbolic motion seen from 30 fm, whose Liénard–Wiechert field is known exactly. The error of
the radiation field fell from 2.4% to 0.1%.

### 2.3 Sub-steps for close encounters: r-RESPA (`ec6de28`)

When two charges pass each other in a time much shorter than $\Delta t$, a fixed step gives the wrong deflection. For
example, at an impact parameter of 0.01 fm the deflection was 0.27 instead of 0.62 rad. Making $\Delta t$ smaller for
everyone would be too slow, because the force calculation scales as $N^2$ and needs the retarded light-cone search. The
remedy, optional (`CoulombSubsteps = 1`), is the **reversible reference system propagator algorithm** (r-RESPA), a
multiple-time-step method from molecular dynamics.

*Which pairs are close.* At the start of each step, every charged pair is examined using straight-line trajectories.
From their closest distance $d$ within the step (at least $a$, Sect. 1.1), their relative velocity $\vec w$ and their
reduced mass $\mu$ (with $E/c^2$ as the mass), an encounter time is estimated:

$$
\tau = \min\!\left(\frac{d}{|\vec w|},\; \sqrt{\frac{d^3\,\mu}{k\,|q q'|}}\right).
$$

The first term is the passage time, the second the time in which the Coulomb force alone changes the distance by
about $d$. If $\Delta t > \tau/\eta$ (with the accuracy $\eta$ = `CoulombSubstepAccuracy`, default 0.05) and
$d <$ `CoulombSubstepDistance`, the pair is close. It then gets
$M = 2^{\lceil\log_2(\Delta t/\eta\tau)\rceil} \le M_\text{max}$ sub-steps. The closest approach of two straight lines
is at $s = -\vec D\cdot\vec w/|\vec w|^2$, clamped to the step:

**`build/src/CoulombAfterburner.cxx`, lines 1017–1049**
```cpp
            Vec3<Length> tD = PositionOf(*tA) - PositionOf(*tB);
            Vec3<Speed> tW = VelocityOf(*tA) - VelocityOf(*tB);
            auto tW2 = Mag2(tW);
            Time tS = Time::zero();
            if (tW2 > decltype(tW2)::zero()) {
                tS = Time(-Dot(tD, tW) / tW2);
                if (tS < Time::zero()) tS = Time::zero();
                if (tS > m_StepSize) tS = m_StepSize;
            }
            Length tDMin = Mag(tD + tW * tS);
            // ... (siblings: not closer than the cut-off of Sect. 1.2)
            // Below m_MinDistance the force does not grow any more: the encounter is not shorter than at that distance
            if (tDMin < m_MinDistance) tDMin = m_MinDistance;
            if (tDMin > m_SubstepDistance) continue;

            CoulombUnits::Energy tEA = EnergyOf(*tA), tEB = EnergyOf(*tB);
            Mass tMu = tSpectatorA ? Mass(tEB / square(c)) : tSpectatorB ? Mass(tEA / square(c)) : Mass(tEA * tEB / ((tEA + tEB) * square(c)));
            Int_t tCharges = TMath::Abs(tA->GetParticleType()->GetCharge() * tB->GetParticleType()->GetCharge());
            Time tEncounter = Time(sqrt(pow<3>(tDMin) * tMu / (kCoulomb * tCharges)));
            if (tW2 > decltype(tW2)::zero()) {
                Time tPassage = Time(tDMin / Mag(tW));
                if (tPassage < tEncounter) tEncounter = tPassage;
            }
            double tSubsteps = (m_StepSize / (m_SubstepAccuracy * tEncounter)).numerical_value_in(one);
            if (!(tSubsteps > 1)) continue;
            int tN = 1;
            while (tN < tSubsteps && tN < m_SubstepMax) tN *= 2;
            tN = TMath::Min(tN, m_SubstepMax);
```

Close pairs that share a particle form a group (a union–find over the pairs, in the lines that follow).

*Splitting the force.* For a particle in a group, $\vec F = \vec F_\text{far} + \vec F_\text{close}$. The step becomes

$$
\vec p \mathrel{+}= \tfrac12\vec F_\text{far}(t_n)\,\Delta t
\;\;\longrightarrow\;\;
M \text{ velocity-Verlet sub-steps of } h = \Delta t/M \text{ with } \vec F_\text{close}
\;\;\longrightarrow\;\;
\vec p \mathrel{+}= \tfrac12\vec F_\text{far}(t_{n+1})\,\Delta t .
$$

The first half kick is applied in `IntegrateCloseGroup` (line 1104), the last one in the momentum update of
Sect. 2.1. Inside the group the field of a *uniformly moving* charge at its simultaneous position is used. This is the
Liénard–Wiechert field without acceleration, and it is exact for the spectators:

$$
\vec E = \frac{k q'(1-\beta^2)\,\vec R}{\left(R^2 - |\vec\beta\times\vec R|^2\right)^{3/2}},\qquad \vec B = \vec\beta\times\vec E .
$$

**`build/src/CoulombAfterburner.cxx`, lines 963–976**
```cpp
Vec3<Force> CoulombAfterburner::UniformMotionForce(Int_t aCharges, const Vec3<Length> &aR, const Vec3<Speed> &aSourceVelocity,
        const Vec3<Speed> &aTestVelocity, Length aMinDistance)
{
    // Field of a uniformly moving charge at its present position (the Lienard-Wiechert field without acceleration):
    // E = k q' (1 - beta^2) R / (R^2 - |beta x R|^2)^(3/2), c B = beta x E, force q E + q v x B. The distance in the
    // rest frame of the source is gamma sqrt(R^2 - |beta x R|^2)
    Vec3<Dimensionless> tBetaSource = aSourceVelocity / c;
    Vec3<Dimensionless> tBetaTest = aTestVelocity / c;
    Length tD = Length(sqrt(Mag2(aR) - Mag2(Cross(tBetaSource, aR))));
    Vec3<Force> tE = kCoulomb * aCharges * (1 - Mag2(tBetaSource)) * aR / pow<3>(tD)
        * FieldFactor(tD / sqrt(1 - Mag2(tBetaSource)), aMinDistance);
    // Using BAC-CAB rule for beta_test x (beta_source x E)
    return tE + tBetaSource * Dot(tBetaTest, tE) - tE * Dot(tBetaTest, tBetaSource);
}
```

Each sub-step is a kick–drift–kick velocity Verlet step. As in Sect. 2.1, the force at the end of the sub-step is
evaluated twice, the second time with the predicted velocities, so that the magnetic part is second order:

**`build/src/CoulombAfterburner.cxx`, lines 1137–1156**
```cpp
        for (size_t i = 0; i < tN; ++i) {
            if (!tSpectator[i]) tP[i] += 0.5 * tF[i] * tH;
        }
        tUpdateVelocities();
        for (size_t i = 0; i < tN; ++i) {
            tX[i] += tV[i] * tH;
        }
        // The magnetic part depends on the velocities at the end of the sub-step: evaluate the force once with the
        // velocities after the first half kick, and again with the velocities predicted from it (second order)
        tCloseForces();
        std::vector<Vec3<Momentum> > tPHalf = tP;
        for (size_t i = 0; i < tN; ++i) {
            if (!tSpectator[i]) tP[i] = tPHalf[i] + 0.5 * tF[i] * tH;
        }
        tUpdateVelocities();
        tCloseForces();
        for (size_t i = 0; i < tN; ++i) {
            if (!tSpectator[i]) tP[i] = tPHalf[i] + 0.5 * tF[i] * tH;
        }
        tUpdateVelocities();
```

In a full simulation about 1500 pair-steps per event are sub-stepped, with at most 128 sub-steps, and the run time is
unchanged.

### 2.4 Normalisation of the multiplicity integral (`4d636b4`)

The multiplicities are computed by Monte Carlo integration over a six-dimensional hypercube. The variables are
$r\in(0,R)$, $\theta, \theta_p \in (0,\pi)$, $\phi, \phi_p\in(0,2\pi)$ and $\zeta\in(0,1)$, with $p = \zeta/(1-\zeta)$.
The integral is

$$
N \approx V_\text{hc}\,\langle f\rangle,\qquad V_\text{hc} = R\,(2\pi^2)^2 .
$$

**`build/src/Integrator.cxx`, line 340**
```cpp
  tMulti *= mFOModel->GetHyperCubeVolume() / (1.0 * aNSamplesActual);
```

$V_\text{hc}$ was computed only once, in the constructor of the SR model, with the *starting* radius $R_0$. After the
radius tuning (Sect. 2.5) changed $R$ through `SetR`, every multiplicity was multiplied by $R_0/R$. The tuned radius was
therefore wrong, for example 9.26 fm instead of 8.17 fm for Ag+Ag at $H = 0.02$ GeV and $\delta = 0.8$. Particle
ratios were not affected, but the size and the flow of the source were. The fix: `SetR`, which used to set only `mR`,
now also recomputes the volume, and the constructor uses it too.

**`build/src/Model_SR.cxx`, lines 54–69**
```cpp
Model_SR::Model_SR(TRandom2* aRandom, Configurator* aMainConfig)
    : Model(aRandom, aMainConfig) 
{
    mName = "SR";
    mThermo = new Thermodynamics();
    ReadParameters();
    Description();
    SetR(mR);
}

void Model_SR::SetR(const double aR)
{
    mR = aR;
    // r in (0, R), (theta, phi) and (theta_p, phi_p) in (0, pi) x (0, 2 pi), zeta in (0, 1)
    mHyperCube = mR * 2*TMath::Pi()*Pi() * 2*TMath::Pi()*Pi();
}
```

Multiplicities are cached in a file named after a hash of the model parameters. A tag in the hash prevents caches from
before the fix from being reused:

**`build/src/Model_SR.cxx`, lines 395–398**
```cpp
        oss << mThermo->GetTemperature() ;
        // Until the hypercube volume followed the radius set by Integrator::AdjustRadius, the multiplicities were
        // scaled by the starting radius over the final one: the tag keeps the caches written then from being used
        oss << "hypercubeR";
```

### 2.5 Tuning the radius to the proton yield (`a287046`, `d39beaf`, `6cc529d`)

One Monte Carlo integration of the proton multiplicity fluctuates by 2–3 protons. The loop, however, required
agreement to 0.05 and damped its steps by 1/iteration, so it stopped only when a result happened to fall within that
window (70 iterations in one case). Now each round averages 16 integrations, which also gives the error $\sigma$ of
the average. Because the multiplicity grows roughly as the volume, the radius is updated as

$$
R_{k+1} = R_k\left(\frac{N_\text{req}}{\bar N_k}\right)^{1/3},
$$

and the loop stops when $|\bar N_k - N_\text{req}| \le \max(0.05,\,2\sigma)$, after at most 10 rounds. Typically 3–6
rounds are needed. If a step would cross the causality limit of Sect. 1.6, the yield is computed once just below the
limit. If it is too low even there, the program stops; otherwise the step is shortened to half the distance to the
limit.

**`build/src/Integrator.cxx`, lines 359–404**
```cpp
  auto tAverage = [&](Double_t &aError) {
    Double_t tSum = 0, tSum2 = 0;
    for (Int_t i = 0; i < kAveraged; i++) {
      Double_t tMult = this->Integrate(tProtonType);
      tSum += tMult;
      tSum2 += tMult * tMult;
    }
    Double_t tMean = tSum / kAveraged;
    aError = TMath::Sqrt(TMath::Max(0., tSum2 / kAveraged - tMean * tMean) / (kAveraged - 1));
    return tMean;
  };
  // Beyond this radius the flow is faster than light: the radius stays below it, halving the distance to it
  // when a step would cross it, after checking once that the required multiplicity is reached below it
  Double_t tLimitR = 0.999 * aModel->GetMaxR();
  bool tLimitChecked = false;
  Double_t tError;
  Double_t tMult = tAverage(tError);
  for (Int_t tRound = 1; ; tRound++) {
    Double_t tOldR = aModel->GetR();
    // ...
    if (TMath::Abs(tMult - aRequiredProtons) <= TMath::Max(kTolerance, 2 * tError)) break;
    if (tRound == kMaxRounds) {
      // ...
      break;
    }
    Double_t tNewR = tOldR * TMath::Power(aRequiredProtons / tMult, 1./3);
    if (!(tNewR < tLimitR)) {
      if (!tLimitChecked) {
        aModel->SetR(tLimitR);
        Double_t tLimitError;
        Double_t tLimitMult = tAverage(tLimitError);
        if (tLimitMult + 2 * tLimitError < aRequiredProtons) {
          // ... (message)
          exit(_ERROR_GENERAL_UNSUPORTED_VALUE_);
        }
        tLimitChecked = true;
      }
      tNewR = 0.5 * (tOldR + tLimitR);
    }
    aModel->SetR(tNewR);
    tMult = tAverage(tError);
  }
```

A grid file supplies the starting radius. Values of $(H,\epsilon,\delta)$ outside its range used to be replaced by the
nearest grid edge *in the model itself*, so the requested parameters were silently not the ones simulated. They are
now clamped only for looking up the starting value (`6cc529d`), and a starting radius beyond $R_\text{max}$ is lowered
to $0.95\,R_\text{max}$ with a warning (`Model_SR.cxx`, lines 373–380).

---

## 3. Other changes affecting the results

### 3.1 The afterburner was applied twice per event (`eb69870`)

The list of afterburners still contained an old loop next to the new one, so **every afterburner ran twice per
event**. The Coulomb momentum changes were therefore applied twice. The fix removed two lines:

**`build/src/ListAfterburner.cxx`, lines 15–20** (with the removed lines marked `-`)
```diff
 void ListAfterburner::Apply(Event *tEvent)
 {
     for (auto afterburner : afterburners) {
         afterburner->Apply(tEvent);
     }
-    vector<AbstractAfterburner*>::iterator it = afterburners.begin();
-    for ( ; it != afterburners.end(); ++it) { (*it)->Apply(tEvent); }
 }
```

In addition, when events were read from files (`therm2_coulomb`), `Finalize()` was called instead of `Init()` before
the event loop, so the afterburners were never initialised.

### 3.2 Random numbers (`b646477`)

ROOT's global generator `gRandom` draws the masses of resonances with finite width (`TH1::GetRandom` in Sect. 1.5) and
the impact parameters and spectators of the Coulomb afterburner. It was never seeded. These quantities therefore did
not depend on the `Seed` setting: they were *identical in all cluster jobs*, and they differed between runs with and
without the afterburner. It is now seeded from the configuration:

**`build/src/therm2_events.cxx`, lines 130–132**
```cpp
  // ROOT's global generator draws the masses of resonances with a finite width (TH1::GetRandom) and the impact
  // parameters and spectators of the Coulomb afterburner (TGlauberMC): seed it from the configuration as well
  gRandom->SetSeed(sRandomize ? 0 : 7919 + sSeed);
```

### 3.3 Isolating invalid particles (`b660826`, `1709e3b`, `d39beaf`)

A single particle with a NaN momentum (for example from Sect. 1.5) made the forces on all charged particles NaN,
because each force is a sum over all pairs. Such particles are now reported, left unchanged and excluded from the
field. They are given an empty range of time steps, so they are neither propagated nor seen as sources:

**`build/src/CoulombAfterburner.cxx`, lines 1242–1249**
```cpp
        if (!HasFiniteKinematics(*tPartIter))
        {
            // A single particle with NaN momentum or position would turn the forces on all charged particles to NaN
            cout << "<CoulombAfterburner::Apply>\tParticle eid " << tPartIter->eid << ", pid " << tPartIter->pid
                << " has a non-finite momentum, mass or position: not propagated and not a source of the field" << endl;
            tFirstStep = m_nSteps;
            tLastStep = 0;
        }
```

Events with no valid particle are skipped (lines 1186–1191). The multiplicity integration stops at the first
non-finite value with a message, instead of producing nearly empty events:

**`build/src/Integrator.cxx`, lines 306–311**
```cpp
    // A single non-finite sample makes the multiplicity NaN, and the events nearly empty
    if (!TMath::Finite(tVal)) {
      PRINT_MESSAGE("<Integrator::Integrate>\tNon-finite integrand " << tVal << " for " << aPartType->GetName()
                    << " after " << tIter << " samples: the parameters of the freeze-out model are not valid");
      exit(_ERROR_GENERAL_UNSUPORTED_VALUE_);
    }
```

### 3.4 Correctness of the stored and read data

- **Positions in ROOT input** (`4d09bf9`): ROOT event files store positions in fm, but the reader passed them on as
  GeV⁻¹ (the internal unit, $1\ \text{GeV}^{-1} = \hbar c/\text{GeV} = 0.197$ fm). Re-running the afterburner on ROOT
  input (`therm2_coulomb`) put all particles about 5 times closer together. Now:

  **`build/src/RootEventReader.cxx`, lines 44–45**
  ```cpp
    // The files contain positions and times in fm, like the text files (see TextEventReader)
    mParticleCoor.SetTXYZ(mParticleCoor.T() / kHbarC, mParticleCoor.X() / kHbarC, mParticleCoor.Y() / kHbarC, mParticleCoor.Z() / kHbarC);
  ```
- **File layout** (`eb960c4`): after the particle class was reorganised, the ROOT branch, which assumes a fixed member
  order in memory, contained scrambled values under the leaf names. Particles are now written through a plain struct;
  the file format is unchanged.
- **Spectator identifiers** (`f787c11`): spectators added to events read from files got identifiers of existing
  particles. The trajectories were stored by identifier, so they got mixed up.
- **Cached momentum** (`aefafa5`): the cached $|\vec p|$ was not initialised and not updated on assignment, so it could
  return garbage or the momentum of another particle.

### 3.5 Physical units in the code (`0779396`)

The afterburner now uses the C++ library *mp-units*: every quantity carries its unit in its type (fm, fm/c, GeV, GeV/c,
GeV/fm). A dimensionally inconsistent formula, such as a missing factor $c$ or $\hbar c$, no longer compiles, and
conversions are automatic. The snippets above show the style: `Vec3<Length>`, `Time`, `Force`, and divisions by
`square(c)` that would be invisible in units with $c = 1$. THERMINATOR's internal length unit is defined as a unit of
its own:

**`build/include/CoulombUnits.h`, lines 29–33**
```cpp
// THERMINATOR's internal unit of positions and times, GeV^-1 = hbar c / GeV (/ c), with hbar c = kHbarC GeV fm
// (THGlobal.h). The ratio must be the same as kHbarC, which CheckInternalUnits() verifies.
inline constexpr struct inverse_gev_length final : named_unit<"hbar_c/GeV", mag_ratio<1973269631, 10000000000> * fm> {
} inverse_gev_length;
inline constexpr auto inverse_gev_time = inverse_gev_length / c;
```

The results are unchanged up to floating-point rounding. The settings of the afterburner, which were compile-time
constants, are now read from the configuration file (`e94cb29`).

### 3.6 Validation

All the changes above were tested against a suite of full-evolution checks (`checks/coulomb`). Each check compares the
afterburner with an independent reference:

| Test | System | Reference |
|---|---|---|
| A | one charged and one neutral particle | no force; coordinates restored |
| B | relativistic Rutherford scattering on $Z = 79$ | exact relativistic Coulomb orbit, fine-step RK4 |
| C | two charges released from rest | analytic non-relativistic solution |
| D | the same pair boosted to $\beta = 0.9$ | Lorentz covariance, $p_T^\text{lab}(t) = p_T^\text{rest}(t/\gamma)$ |
| E | charge in hyperbolic motion | exact Liénard–Wiechert radiation field |
| F, G | decays during scattering or passage | runs without decay, exact impulse |
| H, I, J | Platonic solids, boosted hexagon, random cluster | self-similar solution, covariance, N-body RK4 |
| K, L | configuration; events with only invalid particles | defaults equal the former constants; event skipped |
| M | close encounters with sub-steps | exact relativistic orbit; independence of $\Delta t$ |
| N | cut-off between decay products | energy gain $\tfrac{k}{2}\left(\tfrac1d - \tfrac1r\right)$ |
| O | charges as spheres | fall through a sphere, field of a moving sphere |

The point-charge references are run with $a = 0$. All 99 checks pass.
