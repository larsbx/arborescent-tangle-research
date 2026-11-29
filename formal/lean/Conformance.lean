import Arborescent

/-!
Emit the conformance vectors that `tests/test_formal_vectors.py` checks
against the Python implementations. Usage:
`lake exe conformance ../vectors/conformance.json` (write) or
`lake exe conformance --check ../vectors/conformance.json` (fail if stale).
-/

open Arborescent

def polyMul (a b : List Nat) : List Nat :=
  (List.range (a.length + b.length - 1)).map fun k =>
    Syntax.sumBelow (k + 1) fun i => a.getD i 0 * b.getD (k - i) 0

/-- `(1+q)²(1+q+q²)^(k−2)`, assembled from the proved Gaussian coefficients. -/
def pathPoly (k : Nat) : List Nat :=
  (List.range (k - 2)).foldl (fun p _ => polyMul p (gaussPoly 2 1))
    (polyMul (gaussPoly 1 1) (gaussPoly 1 1))

def arr (l : List String) : String := "[" ++ ", ".intercalate l ++ "]"
def nums (l : List Nat) : String := arr (l.map toString)
def obj (kv : List (String × String)) : String :=
  "{\n" ++ ",\n".intercalate (kv.map fun (k, v) => s!"  \"{k}\": {v}") ++ "\n}\n"

def vectors : String :=
  let range := List.range 7
  obj [
    ("schema", "\"arborescent.formal.vectors.v1\""),
    ("gauss", arr <| range.flatMap fun o => range.map fun r =>
        arr [toString o, toString r, nums (gaussPoly o r)]),
    ("words", arr <| range.flatMap fun o => range.map fun r =>
        arr [toString o, toString r, toString (choose (o + r) r)]),
    ("path", arr <| (List.range 5).map fun i => arr [toString (i + 2), nums (pathPoly (i + 2))]),
    ("syntax", arr <| [1, 2, 3].map fun m =>
        arr [toString m, nums (Syntax.syntaxCounts m 8),
             nums ((List.range 9).map (Syntax.closedCount · m))]),
    ("burnside", arr <| [1, 2, 3].map fun m =>
        arr [toString m, arr ((Syntax.burnside m 7).map fun (a, b, c, d, e) => nums [a, b, c, d, e])])
  ]

def main (args : List String) : IO UInt32 := do
  match args with
  | ["--check", path] =>
      if (← IO.FS.readFile path) == vectors then
        IO.println s!"conformance vectors up to date: {path}"; return 0
      else
        IO.eprintln s!"stale: {path}; regenerate with `lake exe conformance {path}`"; return 1
  | [path] => IO.FS.writeFile path vectors; IO.println s!"wrote {path}"; return 0
  | _ => IO.eprintln "usage: conformance [--check] PATH"; return 2
