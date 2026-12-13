import BNG

open BNG
open BNG.Examples
open BNG.CRNTExport

/-!
# Validation tests for `BNG.CRNTExport`

Verifies that exporting `BNG.ReferenceReactionNetwork` to the `crnt-lean`
`NetworkData` JSON schema preserves species counts, reaction counts, exact
stoichiometric multiplicities (including homodimerization `2 A -> A2`), and
strict vector lengths.
-/

def sampleDimerNet : ReferenceReactionNetwork :=
  { species := [runtimeMixture, runtimeMixture]
    reactions :=
      [ { rule := ⟨0⟩, direction := .forward, reactants := [0, 0], products := [1] }
      , { rule := ⟨0⟩, direction := .reverse, reactants := [1], products := [0, 0] } ] }

example : (toCRNTNetworkData sampleDimerNet).numSpecies = 2 := by decide
example : (toCRNTNetworkData sampleDimerNet).reactions.length = 2 := by decide
example : (toCRNTNetworkData sampleDimerNet).strictVectorLengths = true := by decide
example :
    ((toCRNTNetworkData sampleDimerNet).reactions.head!).source = [2, 0] := by decide
example :
    ((toCRNTNetworkData sampleDimerNet).reactions.head!).target = [0, 1] := by decide

-- General formal guarantees for arbitrary reference reaction networks:
example (net : ReferenceReactionNetwork) :
    (toCRNTNetworkData net).numSpecies = net.species.length :=
  toCRNTNetworkData_numSpecies net

example (net : ReferenceReactionNetwork) :
    (toCRNTNetworkData net).reactions.length = net.reactions.length :=
  toCRNTNetworkData_reactions_length net

example (net : ReferenceReactionNetwork) :
    (toCRNTNetworkData net).strictVectorLengths = true :=
  toCRNTNetworkData_strictVectorLengths net

#eval (toCRNTNetworkData sampleDimerNet).toJSON
