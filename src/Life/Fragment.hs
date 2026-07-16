module Life.Fragment
  ( Fragment (..)
  , ports
  , skeleton
  , saturate
  , saturateLeaving
  , attach
  , closeRing
  , close
  ) where

import Data.Maybe (fromMaybe)
import Data.Map.Strict (Map)
import qualified Data.Map.Strict as Map

import Life.Element (Element (..), valences)
import Life.Molecule
  ( Atom (..)
  , AtomId (..)
  , Bond (..)
  , BondType (..)
  , ChemError
  , Molecule
  , bondOrder
  , molecule
  )

-- | A partial molecular graph: atoms and bonds that need not yet satisfy
-- every valence. The unfilled valences are its open attachment points
-- ("ports"), which are derived from the structure rather than stored.
data Fragment = Fragment
  { fragmentAtoms :: [Atom]
  , fragmentBonds :: [Bond]
  }
  deriving (Eq, Show)

-- | The base (lowest) valence of an element; the target for a neutral atom.
baseValence :: Element -> Int
baseValence = minimum . valences

-- | Total incident bond order at each atom.
incidentOrders :: [Bond] -> Map AtomId Int
incidentOrders = foldr add Map.empty
  where
    add (Bond a b t) m =
      let o = bondOrder t
       in Map.insertWith (+) a o (Map.insertWith (+) b o m)

-- | The open attachment points of a fragment: for each atom, how many
-- valence units remain unfilled. Atoms that are already saturated are omitted.
ports :: Fragment -> [(AtomId, Int)]
ports (Fragment as bs) =
  [ (i, open)
  | Atom i e <- as
  , let open = baseValence e - Map.findWithDefault 0 i orders
  , open > 0
  ]
  where
    orders = incidentOrders bs

-- | Build a heavy-atom skeleton: elements become atoms with ids 0..n-1,
-- and bonds are given by index into that list. No hydrogens are added.
skeleton :: [Element] -> [(Int, Int, BondType)] -> Fragment
skeleton elems bondSpec =
  Fragment
    [Atom (AtomId i) e | (i, e) <- zip [0 ..] elems]
    [Bond (AtomId a) (AtomId b) t | (a, b, t) <- bondSpec]

-- | Fill every open valence with hydrogen.
saturate :: Fragment -> Fragment
saturate = saturateLeaving []

-- | Fill open valences with hydrogen, but leave the given number of open
-- valences on the listed atoms (so they can still act as attachment points).
saturateLeaving :: [(AtomId, Int)] -> Fragment -> Fragment
saturateLeaving keep frag =
  Fragment (fragmentAtoms frag ++ newAtoms) (fragmentBonds frag ++ newBonds)
  where
    orders = incidentOrders (fragmentBonds frag)
    leaveFor i = fromMaybe 0 (lookup i keep)
    needs =
      [ (i, n)
      | Atom i e <- fragmentAtoms frag
      , let n = baseValence e - Map.findWithDefault 0 i orders - leaveFor i
      , n > 0
      ]
    hSpecs = assign (nextId frag) needs
    newAtoms = [Atom (AtomId hid) H | (_, hid) <- hSpecs]
    newBonds = [Bond heavy (AtomId hid) Single | (heavy, hid) <- hSpecs]

    assign _ [] = []
    assign next ((aid, n) : rest) =
      [(aid, j) | j <- [next .. next + n - 1]] ++ assign (next + n) rest

-- | Join two fragments by bonding an atom of the first to an atom of the
-- second. The second fragment's atom ids are shifted to stay disjoint;
-- @bid@ refers to the atom in the second fragment's own numbering.
attach :: Fragment -> AtomId -> Fragment -> AtomId -> BondType -> Fragment
attach a aid b bid bt =
  Fragment
    (fragmentAtoms a ++ fragmentAtoms b')
    (fragmentBonds a ++ fragmentBonds b' ++ [Bond aid bid' bt])
  where
    n = nextId a
    b' = offsetFragment n b
    bid' = shiftId n bid

-- | Add a bond between two atoms already in the same fragment (ring closure).
closeRing :: Fragment -> AtomId -> AtomId -> BondType -> Fragment
closeRing frag x y bt =
  frag {fragmentBonds = fragmentBonds frag ++ [Bond x y bt]}

-- | Turn a completed fragment into a validated molecule. Any still-open port
-- leaves an atom short of its valence, so the molecule validator rejects it.
close :: Fragment -> Either ChemError Molecule
close (Fragment as bs) = molecule as bs

nextId :: Fragment -> Int
nextId (Fragment as _) = 1 + maximum (-1 : [i | Atom (AtomId i) _ <- as])

offsetFragment :: Int -> Fragment -> Fragment
offsetFragment n (Fragment as bs) =
  Fragment
    [Atom (shiftId n i) e | Atom i e <- as]
    [Bond (shiftId n x) (shiftId n y) t | Bond x y t <- bs]

shiftId :: Int -> AtomId -> AtomId
shiftId n (AtomId x) = AtomId (x + n)
