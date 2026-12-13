import BNG.ReactionNetwork

namespace BNG
namespace CRNTExport

/-!
# Bridge from `BNG.ReferenceReactionNetwork` to `crnt-lean` `NetworkData`

Converts a formally derived finite `BNG.ReferenceReactionNetwork` into the exact
stoichiometric `NetworkData` JSON schema consumed by `marpaia/crnt-lean`
(`lake exe analyze --strict`).

This module intentionally depends only on Lean's standard library, preserving
`bng3_semantics`'s lightweight zero-Mathlib dependency footprint while providing
machine-checked invariants on the exported representation.
-/

/-- One reaction in `crnt-lean` `NetworkData` format: dense nonnegative
stoichiometric vectors indexed by canonical species index `0 .. numSpecies - 1`. -/
structure CRNTReactionData where
  source : List Nat
  target : List Nat
  deriving Repr, DecidableEq, BEq, Inhabited

/-- A finite reaction network in `crnt-lean` `NetworkData` format. -/
structure CRNTNetworkData where
  numSpecies : Nat
  reactions : List CRNTReactionData
  deriving Repr, DecidableEq, BEq, Inhabited

/-- Count how many times species index `i` appears in a reactant/product list. -/
def countSpeciesIndex (i : Nat) (indices : List Nat) : Nat :=
  indices.foldl (fun acc j => if j == i then acc + 1 else acc) 0

/-- Build a dense length-`numSpecies` stoichiometry vector from a species-index list. -/
def stoichiometryVector (numSpecies : Nat) (indices : List Nat) : List Nat :=
  (List.range numSpecies).map (fun i => countSpeciesIndex i indices)

theorem stoichiometryVector_length (numSpecies : Nat) (indices : List Nat) :
    (stoichiometryVector numSpecies indices).length = numSpecies := by
  simp [stoichiometryVector]

/-- Export one indexed `BNG.NetworkReaction` to `CRNTReactionData`. -/
def toCRNTReactionData (numSpecies : Nat) (rxn : NetworkReaction) : CRNTReactionData :=
  { source := stoichiometryVector numSpecies rxn.reactants
    target := stoichiometryVector numSpecies rxn.products }

/-- Export a `BNG.ReferenceReactionNetwork` to `CRNTNetworkData`. -/
def toCRNTNetworkData (net : ReferenceReactionNetwork) : CRNTNetworkData :=
  let n := net.species.length
  { numSpecies := n
    reactions := net.reactions.map (toCRNTReactionData n) }

/-- Executable strict-length predicate matching `crnt-lean analyze --strict`. -/
def CRNTNetworkData.strictVectorLengths (data : CRNTNetworkData) : Bool :=
  data.reactions.all (fun r =>
    r.source.length == data.numSpecies && r.target.length == data.numSpecies)

theorem toCRNTNetworkData_numSpecies (net : ReferenceReactionNetwork) :
    (toCRNTNetworkData net).numSpecies = net.species.length := rfl

theorem toCRNTNetworkData_reactions_length (net : ReferenceReactionNetwork) :
    (toCRNTNetworkData net).reactions.length = net.reactions.length := by
  simp [toCRNTNetworkData]

theorem toCRNTNetworkData_strictVectorLengths (net : ReferenceReactionNetwork) :
    (toCRNTNetworkData net).strictVectorLengths = true := by
  simp [CRNTNetworkData.strictVectorLengths, toCRNTNetworkData, toCRNTReactionData,
    stoichiometryVector_length]

/-- Render a list of natural numbers as a compact JSON array. -/
def natListToJSON (xs : List Nat) : String :=
  "[" ++ String.intercalate "," (xs.map toString) ++ "]"

/-- Render one `CRNTReactionData` as compact JSON. -/
def CRNTReactionData.toJSON (r : CRNTReactionData) : String :=
  s!"\{\"source\":{natListToJSON r.source},\"target\":{natListToJSON r.target}}"

/-- Render a `CRNTNetworkData` as compact JSON accepted by `crnt-lean analyze --strict`. -/
def CRNTNetworkData.toJSON (data : CRNTNetworkData) : String :=
  let rxns := String.intercalate "," (data.reactions.map CRNTReactionData.toJSON)
  s!"\{\"numSpecies\":{data.numSpecies},\"reactions\":[{rxns}]}"

end CRNTExport
end BNG
