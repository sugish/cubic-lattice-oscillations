import LocalWindowMean
import LocalWindowScales
import Lean.Util.CollectAxioms

/-! Check the formal part of the short-window argument, not its analytic inputs. -/

open Lean Elab Command

run_cmd
  let allowed := #[``propext, ``Classical.choice, ``Quot.sound]
  for decl in #[``LocalWindow.window_scales,
                ``LocalWindow.Estimate.recover_all,
                ``LocalWindow.window_recovery,
                ``LocalWindow.degree_recovery,
                ``LocalWindow.eventual_separation,
                ``LocalWindow.ordinate_bound] do
    let axioms ← collectAxioms decl
    unless axioms.all (fun a => allowed.contains a) do
      throwError "{decl} uses an unexpected axiom: {axioms}"
    logInfo m!"{decl}: {axioms}"
