{ Console test of thebes_api: SMARTIES case F2 (Au spheroid 90 x 30 nm in water, KxEz: axis and E along the lab x axis), a nanorod
  and a short spectrum }
program test_thebes;

{$mode objfpc}{$H+}

uses
  SysUtils, Math, thebes_api;

var
  Failures: Integer = 0;

procedure CheckRel(const What: string; Got, Expected, Tol: Double);
var
  E: Double;
begin
  E := Abs(Got/Expected - 1.0);
  WriteLn(Format('%-14s %.15g  (MATLAB %.15g, rel. err. %.1e)', [What, Got, Expected, E]));
  if not (E < Tol) then
    Inc(Failures);
end;

procedure LogMessage(message: PChar; user: Pointer); cdecl;
begin
  WriteLn('  [log] ', message);
end;

const
  Lambda: Double = 650.0;
  NHost = 1.33;
  // Axis along the lab x axis, wave along z, E along x: the SMARTIES incidence KxEz
  KxEz: TThebesIncidence = (size: SizeOf(TThebesIncidence); beta: 1.5707963267948966; alpha: 0.0; psi: 0.0);

var
  Msg: string;
  Shape, Rod: PThebesShape;
  T: PThebesTMatrix;
  Opts: TThebesOptions;
  NIdx: array[0..1] of Double;
  QuickErr, LowErr: Double;
  Wisc: LongInt;
  Q: array[0..THEBES_NQ - 1] of Double;
  Field: array[0..THEBES_NFIELD - 1] of Double;
  G, K, Vol: Double;
  NMax, Delta, NQ, NB, HasR, I: LongInt;
  SM: array of Double;
  Lam, NSpec, Spec: array of Double;
  PX, PY, PZ: array[0..2] of Double;
  EF: array[0..17] of Double;
  Orient: TThebesOrientation;
  AutoN, AutoQ: LongInt;
  AutoErr: Double;
  StokesX: array[0..3] of Double = (1.0, 1.0, 0.0, 0.0);
  OrQ: array[0..THEBES_OR_NVALUES - 1] of Double;
  OrRow: array[0..THEBES_ORIENT_NCOLS - 1] of Double;
  Cheb: PThebesShape;

begin
  // Mask FPU exceptions as Lazarus applications should do around C/C++ libraries
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  if not LoadThebes(ThebesLibraryName, Msg) then
  begin
    WriteLn(Msg);
    Halt(2);
  end;
  WriteLn('thebes ', thebes_version(), ', binary interface ', thebes_abi_version());
  thebes_set_log(@LogMessage, nil);

  ThebesCheck(thebes_index(THEBES_MAT_AU, 1, @Lambda, @NIdx[0]));
  K := 2*Pi*NHost/Lambda;
  thebes_options_default(@Opts);
  Opts.get_r := 1;
  ThebesCheck(thebes_spheroid_new(90.0, 30.0, @Shape));
  ThebesCheck(thebes_tmatrix_new(Shape, K, NIdx[0]/NHost, NIdx[1]/NHost, 40, 120, @Opts, @T));
  ThebesCheck(thebes_tmatrix_info(T, @NMax, @Delta, @NQ, @NB, @HasR));
  WriteLn(Format('nmax = %d, delta = %d, nq = %d, nb = %d, R = %d', [NMax, Delta, NQ, NB, HasR]));

  ThebesCheck(thebes_fixed(T, @KxEz, @Q[0]));
  CheckRel('Cext', Q[THEBES_CEXT], 162.29599945903107, 1e-11);
  CheckRel('Csca', Q[THEBES_CSCA], 88.59805184634851, 1e-11);
  CheckRel('Cabs', Q[THEBES_CABS], 73.69794761268254, 1e-11);
  WriteLn(Format('Qext = %.6f, Albedo = %.6f', [Q[THEBES_QEXT], Q[THEBES_ALBEDO]]));
  ThebesCheck(thebes_tmatrix_oa(T, @Q[0]));
  CheckRel('Cextoa', Q[THEBES_CEXT], 23273.00756719126, 1e-11);

  // Aligned particle: axis along x, beam along z, E along x is the KxEz incidence
  thebes_orientation_default(@Orient);
  Orient.beta := Pi/2;
  ThebesCheck(thebes_tmatrix_oriented(T, @Orient, @StokesX[0], @OrQ[0]));
  CheckRel('aligned Cext', OrQ[THEBES_OR_CEXT], 162.29599945903107, 1e-11);
  ThebesCheck(thebes_spectrum_oriented(Shape, 1, @Lambda, @NIdx[0], NHost, 40, 120, nil, @Orient, @StokesX[0], @OrRow[0]));
  CheckRel('aligned spectrum Cext', OrRow[THEBES_ORIENT_CEXT], 162.29599945903107, 1e-9);
  CheckRel('aligned spectrum Cextoa', OrRow[THEBES_ORIENT_CEXT_OA], 23273.00756719126, 1e-9);
  ThebesCheck(thebes_chebyshev_new(20.0, 0.1, 4, @Cheb));
  thebes_shape_free(Cheb);

  // Automatic nmax with its estimated error
  AutoN := 0;
  AutoQ := 0;
  ThebesCheck(thebes_estimate_nmax_nquad_err(Shape, K, NIdx[0]/NHost, NIdx[1]/NHost, nil, 1e-8, @AutoN, @AutoQ, @AutoErr));
  WriteLn(Format('automatic nmax = %d, nquad = %d, estimated error of Cext %.1e', [AutoN, AutoQ, AutoErr]));
  if (AutoN < 1) or (AutoQ < 1) or (AutoErr > 1e-8) then
  begin
    WriteLn('automatic nmax: FAILED');
    Inc(Failures);
  end;
  // Quick error estimate of given values: small at the automatic choice, large far below it
  ThebesCheck(thebes_estimate_error(Shape, 1, @Lambda, @NIdx[0], NHost, nil, AutoN, AutoQ, @QuickErr, @Wisc));
  ThebesCheck(thebes_estimate_error(Shape, 1, @Lambda, @NIdx[0], NHost, nil, 3, 16, @LowErr, nil));
  WriteLn(Format('quick error at nmax = %d: %.1e (Wiscombe %d); at nmax = 3, nquad = 16: %.1e', [AutoN, QuickErr, Wisc, LowErr]));
  if (QuickErr > 1e-6) or (LowErr < 1e-4) or (Wisc < 1) then
  begin
    WriteLn('quick error estimate: FAILED');
    Inc(Failures);
  end;
  ThebesCheck(thebes_surface_field(T, @KxEz, 360, @Field[0]));
  CheckRel('E2', Field[THEBES_E2], 2.494080674208461, 1e-11);
  CheckRel('E2perp', Field[THEBES_E2PERP], 2.453789938774336, 1e-11);
  CheckRel('E4', Field[THEBES_E4], 7.182578890982841, 1e-11);

  // Near field 1 nm above the flat face, on the axis (lab x), with E along the axis
  PX[0] := 16.0;
  PY[0] := 0.0;
  PZ[0] := 0.0;
  ThebesCheck(thebes_field(T, @KxEz, 1, @PX[0], @PY[0], @PZ[0], @EF[0], nil));
  WriteLn(Format('|E|^2 1 nm above the face = %.6f', [Sqr(EF[0]) + Sqr(EF[1]) + Sqr(EF[2]) + Sqr(EF[3]) + Sqr(EF[4]) + Sqr(EF[5])]));

  SetLength(SM, 181*THEBES_SM_NCOLS);
  ThebesCheck(thebes_scattering_matrix(T, 181, @SM[0], @G));
  WriteLn(Format('F11(0) = %.6f, F11(90) = %.6f, F11(180) = %.6f, g = %.6f', [SM[1], SM[90*7 + 1], SM[180*7 + 1], G]));
  thebes_tmatrix_free(T);

  // m = 1 scatters nothing: the near field is the incident wave E = x exp(i k z) inside and outside
  ThebesCheck(thebes_tmatrix_new(Shape, K, 1.0, 0.0, 12, 40, @Opts, @T));
  for I := 0 to 2 do
  begin
    PX[I] := 10.0*I;
    PY[I] := 5.0;
    PZ[I] := 30.0*I - 20.0;
  end;
  ThebesCheck(thebes_field(T, nil, 3, @PX[0], @PY[0], @PZ[0], @EF[0], nil));
  G := 0.0;
  for I := 0 to 2 do
    G := Max(G, Abs(EF[6*I] - Cos(K*PZ[I])) + Abs(EF[6*I + 1] - Sin(K*PZ[I])) + Abs(EF[6*I + 2]) + Abs(EF[6*I + 3]) +
      Abs(EF[6*I + 4]) + Abs(EF[6*I + 5]));
  WriteLn(Format('near field for m = 1: max error %.1e', [G]));
  if not (G < 1e-6) then
    Inc(Failures);
  thebes_tmatrix_free(T);

  // Error path: surface field without R raises EThebesError
  ThebesCheck(thebes_tmatrix_new(Shape, 0.05, 1.5, 0.02, 10, 30, nil, @T));
  try
    ThebesCheck(thebes_surface_field(T, nil, 50, @Field[0]));
    WriteLn('missing E_STATE error: FAILED');
    Inc(Failures);
  except
    on E: EThebesError do
      WriteLn('expected error caught: ', E.Message);
  end;
  thebes_tmatrix_free(T);

  // Gold nanorod with hemispherical caps, 30 x 90 nm, three wavelengths, generic EBCM
  ThebesCheck(thebes_nanorod_new(30.0, 90.0, 15.0, @Rod));
  ThebesCheck(thebes_shape_info(Rod, @Vol, nil, nil, nil, nil));
  WriteLn(Format('nanorod volume %.3f nm^3', [Vol]));
  SetLength(Lam, 3);
  SetLength(NSpec, 6);
  SetLength(Spec, 3*THEBES_SPEC_NCOLS);
  Lam[0] := 600;
  Lam[1] := 740;
  Lam[2] := 850;
  ThebesCheck(thebes_index(THEBES_MAT_AU, 3, @Lam[0], @NSpec[0]));
  thebes_options_default(@Opts);
  Opts.delta := 8;
  Opts.algorithm := THEBES_ALGO_GENERIC;
  ThebesCheck(thebes_spectrum(Rod, 3, @Lam[0], @NSpec[0], NHost, 15, 80, @Opts, @KxEz, 360, @Spec[0]));
  for I := 0 to 2 do
    WriteLn(Format('lambda %4.0f nm: Qext = %8.4f  <Qext> = %8.4f  <|E|^2> = %8.3f', [Lam[I],
      Spec[I*THEBES_SPEC_NCOLS + THEBES_SPEC_FIXED + THEBES_QEXT], Spec[I*THEBES_SPEC_NCOLS + THEBES_SPEC_OA + THEBES_QEXT],
      Spec[I*THEBES_SPEC_NCOLS + THEBES_SPEC_FIELD + THEBES_E2]]));
  thebes_shape_free(Rod);
  thebes_shape_free(Shape);

  if Failures = 0 then
    WriteLn('ALL OK')
  else
    WriteLn(Format('FAILED (%d)', [Failures]));
  ExitCode := Ord(Failures <> 0);
end.
