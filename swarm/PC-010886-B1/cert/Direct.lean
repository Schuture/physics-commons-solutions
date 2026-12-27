import Extract
/-!
Independently replay the selected export from an empty Lean environment.
Reader and the topological export ordering are from NERV-WMY, beta-v1.
Use their drop-in proof of scalar_window only after an identical-type check.
Use the names in the exported proof, with no library import into the
checked environment. Inductive definitions go back through the kernel.
No exported recursor, constructor or quotient implementation is installed.
-/
open Lean

def submit (src : Clone.Map) (ci : ConstantInfo) : IO (Option Declaration) := do
  match ci with
  | .axiomInfo v =>
    unless [`propext, `Quot.sound, `Classical.choice].contains v.name do
      throw (IO.userError s!"Unexpected axiom {v.name}")
    IO.println s!"Axiom {v.name} : {v.type}"
    return some (.axiomDecl v)
  | .quotInfo _ =>
    if ci.name == `Quot then return some .quotDecl
    return none
  | _ => return Clone.submission src ci

def asMap (src : Array ConstantInfo) : Clone.Map :=
  src.foldl (fun m d => m.insert d.name d) {}

def restrict (src : Array ConstantInfo) (roots : Array Name) : IO (Array ConstantInfo) := do
  let m := asMap src
  if m.size != src.size then throw (IO.userError "Duplicate declaration")
  let mut todo := roots
  let mut seen : NameSet := {}
  while !todo.isEmpty do
    let n := todo.back!
    todo := todo.pop
    if seen.contains n then continue
    let some d := m[n]? | throw (IO.userError s!"Missing {n}")
    seen := seen.insert n
    for dep in d.getUsedConstantsAsSet do todo := todo.push dep
    if let .inductInfo v := d then todo := todo ++ v.all.toArray ++ v.ctors.toArray
    if let .quotInfo _ := d then todo := todo ++ #[`Quot, `Quot.mk, `Quot.ind, `Quot.lift, `Eq]
  return src.filter (fun d => seen.contains d.name)

def direct (src : Array ConstantInfo) (targets definitions : Array Name) (strict : Bool) : IO Unit := do
  let names := targets ++ definitions
  let root := `Cubic.beta_exists
  let chosen ← restrict (← Clone.factor src) (#[root] ++ names)
  let m := asMap chosen
  let mut env := (← mkEmptyEnvironment 0).toKernelEnv
  IO.println s!"Reachable declarations {chosen.size}, initial imports {env.header.imports.size}"
  let mut count := 0
  for ci in chosen do
    if ci.isUnsafe || ci.isPartial then throw (IO.userError s!"Unsafe or partial {ci.name}")
    let some d ← submit m ci | continue
    count := count+1
    if count%5000 == 0 then
      IO.println s!"Kernel {count}  {ci.name}"
      (← IO.getStdout).flush
    match env.addDeclCore 0 0 d none with
    | .ok e => env := e
    | .error ex =>
      IO.println s!"Failure {count} {ci.name}"
      throw (IO.userError (← ex.toMessageData {} |>.toString))
  let mut collected : Clone.Map := {}
  let mut changed := 0
  for ci in chosen do
    let some d := env.find? ci.name | throw (IO.userError s!"Missing after replay {ci.name}")
    collected := collected.insert ci.name d
    unless ci.type == d.type && ci.value? (allowOpaque := true) == d.value? (allowOpaque := true) do
      match ci,d with
      | .recInfo _, .recInfo _ =>
        IO.println s!"Regenerated recursor {ci.name}"
        changed := changed+1
      | _, _ => throw (IO.userError s!"Changed statement or proof {ci.name}")
  IO.println s!"Checked {count} kernel submissions, {changed} recursors differ."
  if strict && changed != 0 then throw (IO.userError "Changed recursors")
  for n in #[root] ++ targets do
    let some d := env.find? n | throw (IO.userError s!"Missing target {n}")
    unless d.isTheorem do throw (IO.userError s!"Expected theorem {n}")
    IO.println s!"Accepted {n}"
  writeExpressions collected names
  IO.println "Empty-environment replay complete"

unsafe def main (args : List String) : IO Unit := do
  let (data, _) ← readModuleData "power.bin"
  direct data.constants (← listNames "targets") (← listNames "definitions") (args == ["--strict"])
