## Where the bound-state solvers cut the radial functions

### The former rule

The bound-state solvers (`lschfb`, `lschpb`, `ldiracfb` for the all-electron
atom and `lschvkbb` for the pseudo atom) integrate outward to the classical
turning point $r_t$ (mesh point `mch`) and inward from a starting point
`nin`, where the solution is started as a simple exponential.  Beyond `nin`
the radial function is set to zero.  Formerly

$$
\texttt{nin} = \texttt{mch} + 2.3/\texttt{al}, \qquad r_{nin} = 10\,r_t ,
$$

for every state.

### Why it fails for shallow, compact states

Beyond the turning point a bound state with energy $E<0$ decays as
$e^{-\kappa r}$ with $\kappa=\sqrt{2|E|}$.  The amplitude left at $10\,r_t$ is
$e^{-9\kappa r_t}$.  For deep core states $\kappa r_t$ is large and this is
negligible.  For a shallow but compact valence state it is not: the Cu 3d in
the $3d^{10}4s^1$ reference has $E=-0.185$ Ha and $r_t\approx 1$ bohr, so
$e^{-9\kappa r_t}\approx 10^{-2}$.

Two problems follow.

1. The all-electron state is cut where it has not yet decayed, which shifts
   its eigenvalue and normalisation slightly (for Cu 3d, by $9\times10^{-6}$ Ha
   and 0.14 mHa in the total energy).

2. The all-electron and pseudo solvers cut the same state at different radii.
   In `lschvkbb` the matching point is pushed beyond the projector radius,
   so the pseudo state is cut at about 10 $r_c$, far beyond the all-electron
   cut.  The pseudo and all-electron valence densities then differ between
   the two cuts, although norm conservation requires them to be equal
   outside $r_c$.  Unscreening turns this difference into an error in
   $V_{loc}$:
   - a step in $rV_{loc}+Z_{val}$ near the all-electron cut, which does not
     vanish at large $r$ (for PseudoDojo Cu, $|rV_{loc}+Z_{val}|$ up to
     $5\times10^{-3}$ beyond 6 bohr);
   - the Hartree potential of the misplaced charge everywhere inside, which
     remains even if the tail of $V_{loc}$ is later replaced by $-Z_{val}/r$.

### The rule used now (`tailnin`)

The inward integration starts at

$$
r_{nin} = \max\Big(10\,r_t,\; r_t + \frac{\ln(1/\epsilon)}{\kappa}\Big),
\qquad \kappa=\sqrt{2|E|},\qquad \epsilon = 10^{-8},
$$

that is, where the asymptotic exponential has fallen to $\epsilon$ of its value
at the turning point, but never closer than the former $10\,r_t$.  It is
capped at the end of the mesh.  The approximation ignores the centrifugal
and $-Z_{val}/r$ terms, which make the true tail decay faster, so the cut is
conservative.  For deep states the $10\,r_t$ minimum applies and nothing
changes.

In addition, when the main programs build the all-electron and pseudo
valence densities for unscreening, they record the radius at which the
all-electron solver set each state to zero and pass it to `lschvkbb`
(argument `rforce`), which then starts its inward integration at the same
radius.  The two densities are therefore truncated identically.  All other
calls to `lschvkbb` pass `rforce=0` and use the rule above.

### Effect

For the PseudoDojo 0.4 Cu input:

- $|rV_{loc}+Z_{val}|$ beyond 6 bohr goes from $5.3\times10^{-3}$ to
  $2.7\times10^{-6}$, so $V_{loc}$ reaches $-Z_{val}/r$ by itself.
- The result is converged: $\epsilon=10^{-6}$, $10^{-8}$ and $10^{-10}$ cut the
  3d at 23.7, 31.6 and 39.2 bohr and give the same pseudopotential to
  $3\times10^{-7}$.
- The errors in excitation energies between test configurations drop by
  0.13–0.15 mHa, the error of the former all-electron reference energy.

States that are deep, or shallow but extended, are essentially unchanged.
Elements with shallow, compact valence states (2p of N and O, 3d of Ti to
Zn, 4d and 5d metals) change slightly.
