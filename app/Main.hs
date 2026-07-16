module Main (main) where

import Life.Element (Element (..))
import Life.Molecule

main :: IO ()
main = mapM_ report demos
  where
    demos =
      [ ("water", water)
      , ("methane", methane)
      , ("carbon dioxide", carbonDioxide)
      ]
    report (name, Right m) =
      putStrLn (name ++ ": " ++ molecularFormula m ++ "  mass " ++ show (molecularMass m))
    report (name, Left err) =
      putStrLn (name ++ ": ERROR " ++ show err)

    water =
      molecule
        [Atom (AtomId 0) O, Atom (AtomId 1) H, Atom (AtomId 2) H]
        [Bond (AtomId 0) (AtomId 1) Single, Bond (AtomId 0) (AtomId 2) Single]
    methane =
      molecule
        (Atom (AtomId 0) C : [Atom (AtomId i) H | i <- [1 .. 4]])
        [Bond (AtomId 0) (AtomId i) Single | i <- [1 .. 4]]
    carbonDioxide =
      molecule
        [Atom (AtomId 0) C, Atom (AtomId 1) O, Atom (AtomId 2) O]
        [Bond (AtomId 0) (AtomId 1) Double, Bond (AtomId 0) (AtomId 2) Double]
