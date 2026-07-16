module Life.AminoAcid
  ( AminoAcid (..)
  , standardAminoAcids
  , name
  , threeLetter
  , oneLetter
  , sideChain
  , structure
  ) where

import Life.Element (Element (..))
import Life.Molecule (AtomId (..), BondType (..), ChemError, Molecule)
import Life.Fragment
  ( Fragment
  , attach
  , close
  , saturate
  , saturateLeaving
  , skeleton
  )

-- | The 20 standard proteinogenic amino acids, ordered by three-letter code.
data AminoAcid
  = Ala | Arg | Asn | Asp | Cys
  | Gln | Glu | Gly | His | Ile
  | Leu | Lys | Met | Phe | Pro
  | Ser | Thr | Trp | Tyr | Val
  deriving (Eq, Ord, Show, Enum, Bounded)

standardAminoAcids :: [AminoAcid]
standardAminoAcids = [minBound .. maxBound]

name :: AminoAcid -> String
name Ala = "Alanine"
name Arg = "Arginine"
name Asn = "Asparagine"
name Asp = "Aspartate"
name Cys = "Cysteine"
name Gln = "Glutamine"
name Glu = "Glutamate"
name Gly = "Glycine"
name His = "Histidine"
name Ile = "Isoleucine"
name Leu = "Leucine"
name Lys = "Lysine"
name Met = "Methionine"
name Phe = "Phenylalanine"
name Pro = "Proline"
name Ser = "Serine"
name Thr = "Threonine"
name Trp = "Tryptophan"
name Tyr = "Tyrosine"
name Val = "Valine"

threeLetter :: AminoAcid -> String
threeLetter = show

oneLetter :: AminoAcid -> Char
oneLetter Ala = 'A'
oneLetter Arg = 'R'
oneLetter Asn = 'N'
oneLetter Asp = 'D'
oneLetter Cys = 'C'
oneLetter Gln = 'Q'
oneLetter Glu = 'E'
oneLetter Gly = 'G'
oneLetter His = 'H'
oneLetter Ile = 'I'
oneLetter Leu = 'L'
oneLetter Lys = 'K'
oneLetter Met = 'M'
oneLetter Phe = 'F'
oneLetter Pro = 'P'
oneLetter Ser = 'S'
oneLetter Thr = 'T'
oneLetter Trp = 'W'
oneLetter Tyr = 'Y'
oneLetter Val = 'V'

-- | The shared backbone: an alpha carbon (atom 0) bonded to an amino group,
-- a carboxyl group, and a hydrogen, leaving one open port on the alpha
-- carbon for the side chain.
--
--   Ca(0) - N(1)H2 ; Ca - C(2)(=O(3))-O(4)H ; Ca - H ; Ca - R*
backbone :: Fragment
backbone =
  saturateLeaving [(alphaCarbon, 1)] $
    skeleton
      [C, N, C, O, O]
      [ (0, 1, Single) -- Ca - N
      , (0, 2, Single) -- Ca - carboxyl C
      , (2, 3, Double) -- carboxyl C = O
      , (2, 4, Single) -- carboxyl C - O(H)
      ]

alphaCarbon :: AtomId
alphaCarbon = AtomId 0

-- | The side chain (R group) of each amino acid, as a fragment whose atom 0
-- is the point that bonds to the alpha carbon. Aromatic rings use Kekule
-- (alternating single/double) bonds so valences stay whole. Hydrogens are
-- filled in automatically, leaving the single attachment port.
sideChain :: AminoAcid -> Fragment
sideChain Gly = leaving1 (skeleton [H] [])
sideChain Ala = leaving1 (skeleton [C] [])
sideChain Ser = leaving1 (skeleton [C, O] [(0, 1, Single)])
sideChain Cys = leaving1 (skeleton [C, S] [(0, 1, Single)])
sideChain Thr = leaving1 (skeleton [C, O, C] [(0, 1, Single), (0, 2, Single)])
sideChain Val = leaving1 (skeleton [C, C, C] [(0, 1, Single), (0, 2, Single)])
sideChain Leu =
  leaving1 (skeleton [C, C, C, C] [(0, 1, Single), (1, 2, Single), (1, 3, Single)])
sideChain Ile =
  leaving1 (skeleton [C, C, C, C] [(0, 1, Single), (0, 2, Single), (2, 3, Single)])
sideChain Met =
  leaving1 (skeleton [C, C, S, C] [(0, 1, Single), (1, 2, Single), (2, 3, Single)])
sideChain Lys =
  leaving1
    ( skeleton
        [C, C, C, C, N]
        [(0, 1, Single), (1, 2, Single), (2, 3, Single), (3, 4, Single)]
    )
sideChain Asp =
  leaving1 (skeleton [C, C, O, O] [(0, 1, Single), (1, 2, Double), (1, 3, Single)])
sideChain Glu =
  leaving1
    ( skeleton
        [C, C, C, O, O]
        [(0, 1, Single), (1, 2, Single), (2, 3, Double), (2, 4, Single)]
    )
sideChain Asn =
  leaving1 (skeleton [C, C, O, N] [(0, 1, Single), (1, 2, Double), (1, 3, Single)])
sideChain Gln =
  leaving1
    ( skeleton
        [C, C, C, O, N]
        [(0, 1, Single), (1, 2, Single), (2, 3, Double), (2, 4, Single)]
    )
sideChain Arg =
  -- (CH2)3 - NH - C(=NH) - NH2  (neutral guanidino group)
  leaving1
    ( skeleton
        [C, C, C, N, C, N, N]
        [ (0, 1, Single)
        , (1, 2, Single)
        , (2, 3, Single)
        , (3, 4, Single)
        , (4, 5, Double)
        , (4, 6, Single)
        ]
    )
sideChain Phe =
  -- CH2 - phenyl (benzene ring, Kekule)
  leaving1
    ( skeleton
        [C, C, C, C, C, C, C]
        [ (0, 1, Single)
        , (1, 2, Double)
        , (2, 3, Single)
        , (3, 4, Double)
        , (4, 5, Single)
        , (5, 6, Double)
        , (6, 1, Single)
        ]
    )
sideChain Tyr =
  -- CH2 - phenyl with para hydroxyl
  leaving1
    ( skeleton
        [C, C, C, C, C, C, C, O]
        [ (0, 1, Single)
        , (1, 2, Double)
        , (2, 3, Single)
        , (3, 4, Double)
        , (4, 5, Single)
        , (5, 6, Double)
        , (6, 1, Single)
        , (4, 7, Single) -- para carbon - O(H)
        ]
    )
sideChain His =
  -- CH2 - imidazole (5-ring with two nitrogens, one N-H)
  leaving1
    ( skeleton
        [C, C, N, C, N, C]
        [ (0, 1, Single) -- CH2 - C4
        , (1, 2, Single) -- C4 - N3
        , (2, 3, Double) -- N3 = C2
        , (3, 4, Single) -- C2 - N1
        , (4, 5, Single) -- N1 - C5
        , (5, 1, Double) -- C5 = C4
        ]
    )
sideChain Trp =
  -- CH2 - indole (benzene fused to pyrrole, one N-H)
  leaving1
    ( skeleton
        [C, C, C, N, C, C, C, C, C, C]
        [ (0, 1, Single) -- CH2 - C3
        , (1, 2, Double) -- C3 = C2
        , (2, 3, Single) -- C2 - N1
        , (3, 4, Single) -- N1 - C7a
        , (1, 5, Single) -- C3 - C3a
        , (5, 4, Double) -- C3a = C7a (fusion)
        , (5, 6, Single) -- C3a - C4
        , (6, 7, Double) -- C4 = C5
        , (7, 8, Single) -- C5 - C6
        , (8, 9, Double) -- C6 = C7
        , (9, 4, Single) -- C7 - C7a
        ]
    )
sideChain Pro =
  -- The pyrrolidine side chain bonds at both ends (to Ca and, in structure,
  -- back to the backbone nitrogen). Two ports: atom 0 and atom 2.
  saturateLeaving [(AtomId 0, 1), (AtomId 2, 1)] $
    skeleton [C, C, C] [(0, 1, Single), (1, 2, Single)]

-- | Saturate a side-chain skeleton, leaving one open valence on atom 0 as the
-- attachment point to the alpha carbon.
leaving1 :: Fragment -> Fragment
leaving1 = saturateLeaving [(AtomId 0, 1)]

-- | The fully assembled molecule for an amino acid, built from the backbone
-- plus its side chain and validated. The construction is fixed and known
-- valid (guarded by tests), so a failure here is a programming error.
structure :: AminoAcid -> Molecule
structure aa = case assemble aa of
  Right m -> m
  Left e -> error ("Life.AminoAcid.structure: " ++ show aa ++ ": " ++ show e)

assemble :: AminoAcid -> Either ChemError Molecule
assemble Pro = close (saturate proline)
  where
    -- Assembled directly: proline's side chain closes a ring onto the
    -- backbone nitrogen, so it does not fit the backbone + attach pattern.
    --   Ca(0)-N(1); Ca-C(2)(=O(3))-O(4)H; ring: Ca-Cb(5)-Cg(6)-Cd(7)-N(1)
    proline =
      skeleton
        [C, N, C, O, O, C, C, C]
        [ (0, 1, Single) -- Ca - N
        , (0, 2, Single) -- Ca - carboxyl C
        , (2, 3, Double) -- carboxyl C = O
        , (2, 4, Single) -- carboxyl C - O(H)
        , (0, 5, Single) -- Ca - Cb
        , (5, 6, Single) -- Cb - Cg
        , (6, 7, Single) -- Cg - Cd
        , (7, 1, Single) -- Cd - N (ring closure)
        ]
assemble aa = close (attach backbone alphaCarbon (sideChain aa) (AtomId 0) Single)
