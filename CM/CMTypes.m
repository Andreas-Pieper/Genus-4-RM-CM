d:= 4;
// test
function IsGaloisGroupOfCMField(G)
	if IsPrimitive(G) then return false; end if;
	X := MinimalPartition(G);
	if #X ne d then return false; end if;
	if Sym(2*d)![[Random(x diff {y}): x in X | y in x][1]: y in [1..2*d]] notin G then return false; end if;	
	return true;
end function;

function IsPrimitiveType(G, Phi)
	S := {g: g in G| 1^g in Phi};
	H := [h: h in G| {h*s: s in S} eq S];
	return #G/#H eq 2*d;
end function;


function ReflexType(G, Phi)
	S := {g: g in G| 1^g in Phi};
        Hr := [h: h in G| {s*h: s in S} eq S];
	So := {{s*h: h in Hr}: s in S};
	Phir := {Setseq(o)[1]^(-1): o in So};
	return sub<G|Hr>, Phir;
end function;

// Given CM type Phi, identify which element of CM types
// it is conjugate to
function IdentifyCMType(G, Phi, CMtypes)
  orbit := Setseq({{x^g: x in Phi}: g in G});
  for Phi0 in CMtypes do
    if Phi0 in orbit then
      return Phi0;
    end if;
  end for;
end function;

// Storing exponent bounds in nested associative array
// each key is G; each value is another associative array whose keys are CM types Phi; each value of that is the exponent bound

function Exponents()
	Gs := TransitiveGroups(2*d, IsGaloisGroupOfCMField);
	exps := AssociativeArray();
	for G in Gs do
		A := GroupAlgebra(Rationals(), G);
		X := MinimalPartition(G);
		H := sub<G|[h:h in G| 1^h eq 1]>;
		T,m := Transversal(G, H);
		sig := G![[Random(x diff {y}): x in X | y in x][1]: y in [1..2*d]];
		CMtypes := CartesianProduct([X[i]: i in [1..d]]);
		cmtypeorbits := {};
		for Phi in CMtypes do
			orbit := {{x^g: x in Phi}: g in G};
				Include(~cmtypeorbits, orbit);
			if #CMtypes eq &+[#o: o in cmtypeorbits] then break Phi; end if;
		end for;
		CMtypespri := [Setseq(o)[1]: o in cmtypeorbits| IsPrimitiveType(G, Setseq(o)[1])];
		if TransitiveGroupIdentification(G) in {13, 24} then
			exps[TransitiveGroupIdentification(G)] := {0, 4};
		else
			if CMtypespri ne [] then
				Phi := CMtypespri[1];
				Hr, Phir := ReflexType(G, Phi);
				refl := &+[A!phi: phi in Phir];
				refln := &+[A![g: g in G|1^g eq phi][1]: phi in Phi];
				Mr  := PermutationModule(G, Hr, Rationals());
				M := PermutationModule(G, Rationals());
				T := [t: t in T];
				T0 := [[i: i in [1..#T]| M.i eq M.1*T[j]][1]: j in [1..#T]];
				ParallelSort(~T0 ,~T);
				assert Basis(M) eq [M.1*T[i]: i in [1..#T]];
				Mat := Matrix([Eltseq(&+[Mr.1*phi*T[i]: phi in Phir] ): i in [1..#T]]);
				f := hom<M->Mr|Mat>;
				assert IsModuleHomomorphism(Hom(M,Mr)!f);
				// Want {phi: Mr -> M such that phi*f*iota = iota}
				// where iota: Msig -> M
				V := GHom(Mr,M);
				B := Basis(V);
				Bint := [];
				for b in B do
				bint := Denominator(b)*b;
				Append(~Bint, bint);
				end for;
				Msig := sub< M | [b*sig - b : b in Basis(M)] >;
				Mrsig := sub< Mr | [b*sig - b : b in Basis(Mr)] >;
				// create inclusion map Mrsig -> Mr
				iota := Matrix([Coordinates(M,b) : b in Basis(Msig)]);
				rows := [Eltseq(iota*Mat*b) : b in Bint];
				Append(~rows, Eltseq(iota));
				Rel := Matrix(rows);
				// make matrix integral
				Rel *:= Denominator(Rel);
				Rel := ChangeRing(Rel,Integers());
				k := KernelMatrix(Rel);
				exp := GCD(Eltseq(Rows(Transpose(k))[Ncols(k)]));
				exps[TransitiveGroupIdentification(G)] := exp;
			end if;
		end if;
	end for;
	return exps;
end function;

// FIXME: deal with case when there are 2 CM types
function ExponentsMumfordType(G, poly)
  K<nu> := NumberField(poly);
  F := Subfields(K,2)[1][1]; // quadratic subfield
  assert TransitiveGroupIdentification(G) in {13, 24};
  // copied from Exponents
  A := GroupAlgebra(Rationals(), G);
  X := MinimalPartition(G);
  //H := sub<G|[h:h in G| 1^h eq 1]>;
  H := Stabilizer(G,1);
  subgps_2 := [A`subgroup : A in Subgroups(G : IndexEqual:=2) | H subset A`subgroup];
  assert #subgps_2 eq 1;
  N := subgps_2[1];
  M2 := PermutationModule(G,N,Rationals());
  // now as in Exponents
  T,m := Transversal(G, H);
  sig := G![[Random(x diff {y}): x in X | y in x][1]: y in [1..2*d]];
  CMtypes := CartesianProduct([X[i]: i in [1..d]]);
  cmtypeorbits := {};
  for Phi in CMtypes do
      orbit := {{x^g: x in Phi}: g in G};
          Include(~cmtypeorbits, orbit);
      if #CMtypes eq &+[#o: o in cmtypeorbits] then break Phi; end if;
  end for;
  CMtypespri := [Setseq(o)[1]: o in cmtypeorbits| IsPrimitiveType(G, Setseq(o)[1])];
  if CMtypespri ne [] then
      Phi := CMtypespri[1];
      Hr, Phir := ReflexType(G, Phi);
      refl := &+[A!phi: phi in Phir];
      refln := &+[A![g: g in G|1^g eq phi][1]: phi in Phi];
      Mr  := PermutationModule(G, Hr, Rationals());
      M := PermutationModule(G, Rationals());
      T := [t: t in T];
      T0 := [[i: i in [1..#T]| M.i eq M.1*T[j]][1]: j in [1..#T]];
      ParallelSort(~T0 ,~T);
      assert Basis(M) eq [M.1*T[i]: i in [1..#T]];
      Mat := Matrix([Eltseq(&+[Mr.1*phi*T[i]: phi in Phir] ): i in [1..#T]]);
      f := hom<M->Mr|Mat>;
      assert IsModuleHomomorphism(Hom(M,Mr)!f);
      // Want {phi: Mr -> M such that phi*f*iota = iota} FIXME
      // where iota: Msig -> M
      Msig := sub< M | [b*sig - b : b in Basis(M)] >;
      Mrsig := sub< Mr | [b*sig - b : b in Basis(Mr)] >;
      Mr_sum, ir1, ir2, pr1, pr2 := DirectSum(Mr,M2);
      Mrsig_sum, irsig1, irsig2, prsig1, prsig2 := DirectSum(Mrsig,M2);
      V := GHom(Mr_sum,M);
      B := Basis(V);
      Bint := [];
        for b in B do
          bint := Denominator(b)*b;
        Append(~Bint, bint);
      end for;
      // make module map
      Mat_N := Matrix([Eltseq(M2.1*T[i]): i in [1..#T]]);
      f_N := hom<M->M2|Mat_N>;
      assert IsModuleHomomorphism(Hom(M,M2)!f_N);
      // create map M -> Mr_sum
      Mat_join := HorizontalJoin(Mat, Mat_N); 
      h := hom< M -> Mr_sum | Mat_join>;
      assert IsModuleHomomorphism(Hom(M,Mr_sum)!h);
      // create map Msig -> M
      iota := Matrix([Coordinates(M,b) : b in Basis(Msig)]);
      // create map Msig \oplus M2 -> M \oplus M2
      I2 := IdentityMatrix(Rationals(),2);
      //Mat_blk := DiagonalJoin(<iota, I2>);
      rows := [Eltseq(iota*Mat_join*b) : b in Bint];
      Append(~rows, Eltseq(iota));
      Rel := Matrix(rows);
      // make matrix integral
      Rel *:= Denominator(Rel);
      Rel := ChangeRing(Rel,Integers());
      k := KernelMatrix(Rel);
      exp := GCD(Eltseq(Rows(Transpose(k))[Ncols(k)]));
      e_F := Exponent(ClassGroup(F));
      return exp*e_F;
  end if;
end function;
