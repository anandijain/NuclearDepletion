# NuclearDepletion

see test/runtests.jl for code

## plan
* for each dm create the formula that defines the edges of the graph 

## choices
* restricting to "observed" decaymodes
* if no halflife and has decaymode => short or zero HL (skip the node in graph). There are NO cases that have no HL and no DM
* completely skip nuclides with halflifes in electron volts, since i beleive it almost always means that the decay time is almost zero
* if there is no "levels" at all (thus no hl or dms) then we assume the isotope is stable 
* because there are cases where the branch sums to more than 1 (239Bk), make sure to normalize
* only doing gnd state transitions 

## notes
* what does a halflife in MeV even mean? 
    - these are "energy widths" and usually have an extremely low halflife
* 244 isotopes have no levels at all
* there are nuclides that have 2 different levels with the same energy (152Pm)
* the only cases where an IT occurs in gnd state are these duplicate gnd state levels in the dataset. 
    - this implies that all "real" IT occurs in non gnd state. 
    - it also is the case that these dup gnd states occur later in the ordering of levels, so 
    we should be able to ignore IT completely and just use the first energy level for each nuclide
* 250Cm there exists gnd state principal energy level where SF is the only decay mode (ill defined edge)
* 6H is the only case where there is a nonstable halflife, but no listed decaymodes. so we set T12 => 0 
## todo 
* half life dynamic range
* add in the IT decaymodes and non gnd state nuclides 
* sort the nuclides in a way to make the matrix triangular
* STOP skipping the Inf rate decays and do the closure thing where you skip the node 
* find a computer big enough to simulate or figure out a way to get mtk to compile out all the unnecesary stuff. 
* be able to easily take induced subgraphs and simulate individual decay chains
    - if mtk specializes on u0 then this would be automatic i think 

## questions
* is it always the case that a non ground state "level" does "IT" (isomeric transition) to go to the ground state, or not. and inversely is IT only done in non ground state  
    - if not, then the full case would be a state for every level, not just every isotope
    - if IT only happens in non ground state i think it would be totally valid to just ignore 
    - **There are 6 levels with gnd state IT decaymodes**

## tally of observed decay modes:
julia> tly = tally(arr)
35-element Vector{Pair{Any, Int64}}:
   "β⁻" => 1604
 "ε+β+" => 1357
    "ɑ" => 844
   "IT" => 396
  "β⁻n" => 370
   "εp" => 188
   "SF" => 159
    "ε" => 146
    "p" => 66
 "β⁻2n" => 33
   "εɑ" => 31
  "εSF" => 26
   "2p" => 17
  "ε2p" => 14
    "n" => 12
  "2β⁻" => 11
  "β⁻ɑ" => 11
  "14C" => 7
   "2n" => 6
  "ε3p" => 4
 "β⁻3n" => 4
 "24NE" => 4
 "28MG" => 3
 "B-SF" => 2
   "SI" => 1
 "22NE" => 1
   "MG" => 1
   "3P" => 1
 "25NE" => 1
 "β⁻4n" => 1
 "20NE" => 1
   "NE" => 1
 "34SI" => 1
  "20O" => 1
  "εɑp" => 1

## halflife unit tally 
  13-element Vector{Pair{String, Int64}}:
   "s" => 1192
  "ms" => 890
   "m" => 743
   "h" => 317
   "d" => 212
   "y" => 148
  "us" => 53
  "ns" => 36
 "keV" => 21
 "MeV" => 14
  "eV" => 2
  "fs" => 1
  "ps" => 1

if the unit contains "eV" we set hl to zero,
we reparse m=>min, y=>yr, 