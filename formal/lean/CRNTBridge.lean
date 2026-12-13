import BNG

open BNG
open BNG.Examples
open BNG.CRNTExport

namespace BNG.CRNTBridge

/-!
Executable bridge emitting `crnt-lean` `NetworkData` JSON records (one JSON
object per line) from formally derived `BNG.ReferenceReactionNetwork` instances.
-/

def seedA : Mixture := runtimeMixture.restrictToMolecules [⟨0⟩]
def seedB : Mixture := runtimeMixture.restrictToMolecules [⟨1⟩]

/-- Reversible binding network derived from the worked example signature. -/
def bindingReferenceNet : ReferenceReactionNetwork :=
  model.referenceReactionNetwork 1 [seedA, seedB]

/-- Reversible homodimerization `2 A <-> A2` testing stoichiometric multiplicity 2. -/
def homodimerReferenceNet : ReferenceReactionNetwork :=
  { species := [seedA, runtimeMixture]
    reactions :=
      [ { rule := ⟨0⟩, direction := .forward, reactants := [0, 0], products := [1] }
      , { rule := ⟨0⟩, direction := .reverse, reactants := [1], products := [0, 0] } ] }

def cases : List (String × ReferenceReactionNetwork) :=
  [ ("example_binding_network", bindingReferenceNet)
  , ("reversible_homodimerization", homodimerReferenceNet)
  ]

def emitCase (name : String) (net : ReferenceReactionNetwork) : String :=
  let data := toCRNTNetworkData net
  s!"\{\"case\":\"{name}\",\"wellIndexed\":{net.wellIndexed},\"strictVectorLengths\":{data.strictVectorLengths},\"networkData\":{data.toJSON}}"

def main : IO Unit := do
  for (name, net) in cases do
    IO.println (emitCase name net)

end BNG.CRNTBridge

def main := BNG.CRNTBridge.main
