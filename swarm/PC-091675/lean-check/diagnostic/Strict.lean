import Lean
/-! Walk proof dependencies directly in the private kernel environment.
This separate read-only program does not consult the exported axiom cache.
Its arguments are names of modules to import and to inspect, including
all local prerequisites, one per line in the input file. -/
open Lean

def main (args : List String) : IO UInt32 := do
  let [file] := args | throw <| IO.userError "supply file of module names"
  initSearchPath (← findSysroot)
  let lines := (← IO.FS.lines file).filter (· != "")
  let names := lines.map String.toName
  let requested : NameSet := .ofList names.toList
  let env ← importModules (names.map fun n => ({ module := n } : Import)) {}
  let kernel := env.toKernelEnv
  let mut loaded := 0
  let mut work : Array Name := #[]
  let mut localUnsafe := 0
  let mut allConstants := 0
  let mut irregular := 0
  let mut localPartial := 0
  let mut localAxiom := 0
  let mut theorems := 0
  for m in env.header.moduleNames, d in env.header.moduleData do
    if requested.contains m then
      loaded := loaded + 1
      for c in d.constants do
        allConstants := allConstants + 1
        if !c.isPartial && !c.isUnsafe then work := work.push c.name
        if c.isUnsafe then
          if localUnsafe < 30 then IO.println s!"local unsafe {m} {c.name}"
          localUnsafe := localUnsafe + 1
        if c.isPartial then
          IO.println s!"local partial {m} {c.name}"
          if !c.name.toString.endsWith "._unsafe_rec" then irregular := irregular + 1
          localPartial := localPartial + 1
        if c.isAxiom then
          localAxiom := localAxiom + 1
          IO.println s!"local axiom {m} {c.name}"
        if c.isTheorem then theorems := theorems + 1
  IO.println s!"modules requested {lines.size} inspected {loaded} total imported {env.header.moduleNames.size}"
  IO.println s!"local constants {allConstants} safe roots {work.size} theorems {theorems} unsafe {localUnsafe} partial {localPartial} axioms {localAxiom}"
  if loaded != lines.size || work.isEmpty then return 1
  let mut seen : NameSet := {}
  let mut found : NameSet := {}
  let mut missing := 0
  let mut bad := 0
  while !work.isEmpty do
    let n := work.back!
    work := work.pop
    if seen.contains n then continue
    seen := seen.insert n
    match kernel.find? n with
    | none =>
      if missing < 20 then IO.println s!"missing {n}"
      missing := missing + 1
    | some c =>
      if c.isAxiom then found := found.insert n
      if c.isPartial || c.isUnsafe then
        if bad < 12 then IO.println s!"reached from safe declarations {n}"
        bad := bad + 1
      for dep in c.getUsedConstantsAsSet do
        if !seen.contains dep then work := work.push dep
  let axioms := found.toArray.qsort Name.lt
  IO.println s!"visited {seen.size} missing {missing} unsafe-or-partial dependencies {bad} axioms {axioms}"
  if missing > 0 || bad > 0 || localUnsafe > 0 || irregular > 0 || localAxiom > 0 || axioms.any (fun n =>
      !([`propext, `Classical.choice, `Quot.sound].contains n)) then return 1
  return 0
