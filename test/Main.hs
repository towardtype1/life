module Main (main) where

import Test.Hspec
import Test.Hspec.QuickCheck (prop)
import Test.QuickCheck (Property, elements, forAll, property, (===))
import Data.Either (isRight)
import Life.Element
import Life.Molecule

main :: IO ()
main = hspec $ do
  elementSpec
  moleculeConstructionSpec
  moleculeChemistrySpec
  moleculePropertySpec

elementSpec :: Spec
elementSpec =
  describe "Life.Element" $ do
    it "knows carbon's atomic number" $
      atomicNumber C `shouldBe` 6
    it "knows carbon's symbol" $
      symbol C `shouldBe` "C"
    it "lists carbon's valence as [4]" $
      valences C `shouldBe` [4]
    it "lists sulfur's valences as [2,4,6]" $
      valences S `shouldBe` [2, 4, 6]
    it "enumerates all six CHNOPS elements" $
      length allElements `shouldBe` 6
    it "gives oxygen's standard weight" $
      atomicWeight O `shouldSatisfy` (\w -> abs (w - 15.999) < 1e-9)

moleculeConstructionSpec :: Spec
moleculeConstructionSpec =
  describe "Life.Molecule construction" $ do
    it "accepts water" $
      waterM `shouldSatisfy` isRight
    it "accepts methane" $
      methaneM `shouldSatisfy` isRight
    it "accepts ammonia" $
      ammoniaM `shouldSatisfy` isRight
    it "accepts carbon dioxide with double bonds" $
      co2M `shouldSatisfy` isRight
    it "rejects a carbon with only three bonds" $
      molecule
        (Atom (AtomId 0) C : [Atom (AtomId i) H | i <- [1 .. 3]])
        [Bond (AtomId 0) (AtomId i) Single | i <- [1 .. 3]]
        `shouldBe` Left (BadValence (AtomId 0) C 3 [4])
    it "rejects a bond to a non-existent atom" $
      molecule
        [Atom (AtomId 0) O, Atom (AtomId 1) H]
        [Bond (AtomId 0) (AtomId 1) Single, Bond (AtomId 0) (AtomId 99) Single]
        `shouldBe` Left (BondReferencesUnknownAtom (AtomId 99))
    it "rejects a self-bond" $
      molecule
        [Atom (AtomId 0) O]
        [Bond (AtomId 0) (AtomId 0) Double]
        `shouldBe` Left (SelfBond (AtomId 0))
    it "rejects two disconnected fragments" $
      molecule
        [Atom (AtomId i) H | i <- [0 .. 3]]
        [Bond (AtomId 0) (AtomId 1) Single, Bond (AtomId 2) (AtomId 3) Single]
        `shouldBe` Left Disconnected

moleculeChemistrySpec :: Spec
moleculeChemistrySpec =
  describe "Life.Molecule chemistry" $ do
    it "computes water's formula" $
      fmap molecularFormula waterM `shouldBe` Right "H2O"
    it "computes water's mass" $
      fmap molecularMass waterM `shouldSatisfy` massNear 18.015
    it "computes methane's formula" $
      fmap molecularFormula methaneM `shouldBe` Right "CH4"
    it "computes methane's mass" $
      fmap molecularMass methaneM `shouldSatisfy` massNear 16.043
    it "computes carbon dioxide's formula" $
      fmap molecularFormula co2M `shouldBe` Right "CO2"
    it "renders ammonia in Hill order (no carbon, so alphabetical: H3N)" $
      fmap molecularFormula ammoniaM `shouldBe` Right "H3N"

moleculePropertySpec :: Spec
moleculePropertySpec =
  describe "Life.Molecule properties" $
    prop "formula is independent of atom and bond ordering" $
      forAll (elements allElements) formulaOrderInvariant

formulaOrderInvariant :: Element -> Property
formulaOrderInvariant e =
  let n = minimum (valences e)
      as = Atom (AtomId 0) e : [Atom (AtomId i) H | i <- [1 .. n]]
      bs = [Bond (AtomId 0) (AtomId i) Single | i <- [1 .. n]]
   in case (molecule as bs, molecule (reverse as) (reverse bs)) of
        (Right m1, Right m2) -> molecularFormula m1 === molecularFormula m2
        _ -> property False

waterM, methaneM, co2M, ammoniaM :: Either ChemError Molecule
waterM =
  molecule
    [Atom (AtomId 0) O, Atom (AtomId 1) H, Atom (AtomId 2) H]
    [Bond (AtomId 0) (AtomId 1) Single, Bond (AtomId 0) (AtomId 2) Single]
methaneM =
  molecule
    (Atom (AtomId 0) C : [Atom (AtomId i) H | i <- [1 .. 4]])
    [Bond (AtomId 0) (AtomId i) Single | i <- [1 .. 4]]
co2M =
  molecule
    [Atom (AtomId 0) C, Atom (AtomId 1) O, Atom (AtomId 2) O]
    [Bond (AtomId 0) (AtomId 1) Double, Bond (AtomId 0) (AtomId 2) Double]
ammoniaM =
  molecule
    (Atom (AtomId 0) N : [Atom (AtomId i) H | i <- [1 .. 3]])
    [Bond (AtomId 0) (AtomId i) Single | i <- [1 .. 3]]

massNear :: Double -> Either ChemError Double -> Bool
massNear target (Right m) = abs (m - target) < 1e-3
massNear _ (Left _) = False
