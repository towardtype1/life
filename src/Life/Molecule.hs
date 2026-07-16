module Life.Molecule
  ( AtomId (..)
  , Atom (..)
  , BondType (..)
  , bondOrder
  , Bond (..)
  , Molecule
  , atoms
  , bonds
  , ChemError (..)
  , molecule
  , molecularMass
  , molecularFormula
  ) where

import Data.List (sortBy)
import Data.Ord (comparing)
import Data.Map.Strict (Map)
import qualified Data.Map.Strict as Map
import Data.Set (Set)
import qualified Data.Set as Set

import Life.Element (Element (..), atomicWeight, symbol, valences)

newtype AtomId = AtomId Int
  deriving (Eq, Ord, Show)

data Atom = Atom
  { atomId :: AtomId
  , element :: Element
  }
  deriving (Eq, Ord, Show)

data BondType = Single | Double | Triple
  deriving (Eq, Ord, Show)

bondOrder :: BondType -> Int
bondOrder Single = 1
bondOrder Double = 2
bondOrder Triple = 3

data Bond = Bond AtomId AtomId BondType
  deriving (Eq, Ord, Show)

data Molecule = Molecule [Atom] [Bond]
  deriving (Eq, Show)

atoms :: Molecule -> [Atom]
atoms (Molecule as _) = as

bonds :: Molecule -> [Bond]
bonds (Molecule _ bs) = bs

data ChemError
  = EmptyMolecule
  | DuplicateAtomId AtomId
  | BondReferencesUnknownAtom AtomId
  | SelfBond AtomId
  | DuplicateBond AtomId AtomId
  | BadValence AtomId Element Int [Int]
  | Disconnected
  deriving (Eq, Show)

molecule :: [Atom] -> [Bond] -> Either ChemError Molecule
molecule as bs = do
  checkNonEmpty as
  checkUniqueIds as
  mapM_ (checkBondRefs idSet) bs
  mapM_ checkSelfBond bs
  checkNoDuplicateBonds bs
  mapM_ (checkValence orders) as
  checkConnected as bs
  pure (Molecule as bs)
  where
    idSet = Set.fromList (map atomId as)
    orders = incidentOrders bs

checkNonEmpty :: [Atom] -> Either ChemError ()
checkNonEmpty [] = Left EmptyMolecule
checkNonEmpty _ = Right ()

checkUniqueIds :: [Atom] -> Either ChemError ()
checkUniqueIds = go Set.empty . map atomId
  where
    go _ [] = Right ()
    go seen (i : is)
      | i `Set.member` seen = Left (DuplicateAtomId i)
      | otherwise = go (Set.insert i seen) is

checkBondRefs :: Set AtomId -> Bond -> Either ChemError ()
checkBondRefs ids (Bond a b _)
  | not (a `Set.member` ids) = Left (BondReferencesUnknownAtom a)
  | not (b `Set.member` ids) = Left (BondReferencesUnknownAtom b)
  | otherwise = Right ()

checkSelfBond :: Bond -> Either ChemError ()
checkSelfBond (Bond a b _)
  | a == b = Left (SelfBond a)
  | otherwise = Right ()

checkNoDuplicateBonds :: [Bond] -> Either ChemError ()
checkNoDuplicateBonds = go Set.empty
  where
    key (Bond a b _) = (min a b, max a b)
    go _ [] = Right ()
    go seen (bond : rest)
      | k `Set.member` seen = Left (uncurry DuplicateBond k)
      | otherwise = go (Set.insert k seen) rest
      where
        k = key bond

incidentOrders :: [Bond] -> Map AtomId Int
incidentOrders = foldl' add Map.empty
  where
    add m (Bond a b t) =
      let o = bondOrder t
       in Map.insertWith (+) a o (Map.insertWith (+) b o m)

checkValence :: Map AtomId Int -> Atom -> Either ChemError ()
checkValence orders (Atom i e) =
  let observed = Map.findWithDefault 0 i orders
   in if observed `elem` valences e
        then Right ()
        else Left (BadValence i e observed (valences e))

checkConnected :: [Atom] -> [Bond] -> Either ChemError ()
checkConnected [] _ = Right ()
checkConnected as@(a0 : _) bs =
  let ids = map atomId as
      adj = adjacency bs
      start = atomId a0
      reachable = dfs adj (Set.singleton start) [start]
   in if Set.size reachable == length ids
        then Right ()
        else Left Disconnected

adjacency :: [Bond] -> Map AtomId [AtomId]
adjacency = foldl' add Map.empty
  where
    add m (Bond a b _) =
      Map.insertWith (++) a [b] (Map.insertWith (++) b [a] m)

dfs :: Map AtomId [AtomId] -> Set AtomId -> [AtomId] -> Set AtomId
dfs _ visited [] = visited
dfs adj visited (x : stack) =
  let neighbours = Map.findWithDefault [] x adj
      fresh = filter (`Set.notMember` visited) neighbours
      visited' = foldr Set.insert visited fresh
   in dfs adj visited' (fresh ++ stack)

molecularMass :: Molecule -> Double
molecularMass m = sum [atomicWeight (element a) | a <- atoms m]

molecularFormula :: Molecule -> String
molecularFormula m = concatMap render (hillOrder (Map.toList (elementCounts m)))
  where
    render (e, n)
      | n == 1 = symbol e
      | otherwise = symbol e ++ show n

elementCounts :: Molecule -> Map Element Int
elementCounts m = foldl' bump Map.empty (atoms m)
  where
    bump acc a = Map.insertWith (+) (element a) 1 acc

hillOrder :: [(Element, Int)] -> [(Element, Int)]
hillOrder cs
  | any ((== C) . fst) cs = carbon ++ hydrogen ++ others
  | otherwise = sortBy (comparing (symbol . fst)) cs
  where
    carbon = filter ((== C) . fst) cs
    hydrogen = filter ((== H) . fst) cs
    others =
      sortBy
        (comparing (symbol . fst))
        (filter (\(e, _) -> e /= C && e /= H) cs)
