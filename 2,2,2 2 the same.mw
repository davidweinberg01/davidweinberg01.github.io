{VERSION 6 0 "IBM INTEL NT" "6.0" }
{USTYLETAB {CSTYLE "Maple Input" -1 0 "Courier" 0 1 255 0 0 1 0 1 0 0 
1 0 0 0 0 1 }{CSTYLE "2D Math" -1 2 "Times" 0 1 0 0 0 0 0 0 2 0 0 0 0 
0 0 1 }{CSTYLE "2D Output" 2 20 "" 0 1 0 0 255 1 0 0 0 0 0 0 0 0 0 1 }
{PSTYLE "Normal" -1 0 1 {CSTYLE "" -1 -1 "Times" 1 12 0 0 0 1 2 2 2 2 
2 2 1 1 1 1 }1 1 0 0 0 0 1 0 1 0 2 2 0 1 }{PSTYLE "Error" -1 8 1 
{CSTYLE "" -1 -1 "Courier" 1 10 255 0 255 1 2 2 2 2 2 1 1 1 3 1 }1 1 
0 0 0 0 1 0 1 0 2 2 0 1 }{PSTYLE "Maple Output" -1 11 1 {CSTYLE "" -1 
-1 "Times" 1 12 0 0 0 1 2 2 2 2 2 2 1 1 1 1 }3 3 0 0 0 0 1 0 1 0 2 2 
0 1 }{PSTYLE "Maple Output" -1 12 1 {CSTYLE "" -1 -1 "Times" 1 12 0 0 
0 1 2 2 2 2 2 2 1 1 1 1 }1 3 0 0 0 0 1 0 1 0 2 2 0 1 }}
{SECT 0 {EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 25 "restart: with(algcur
ves):" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 264 "The puiseux program can
 give unnecessarily large answers. Reading the following code into Map
le before using the puiseux command will help to prevent one (but not \+
all) of the causes of these large answers, namely it will help to prev
ent some unnecessary expanding." }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 
1 0 2225 "`algcurves/lift_exp` := proc(v, f, x, y)\nlocal i, ii, r, re
s, v7, vv7, v3, ext, a, j, n, np, ram, j3;\n    if v[5] = 1 then retur
n \{v\} end if;\n    v3 := degree(v[3], x);\n    res := \{\};\n    r :
= v[1] + y*x^v[2];\n    vv7 := v[7]*v3 + v[2] - 1;\n    vv7 := vv7 + v
[5];\n    ii := `algcurves/truncate_subs`(subs(x = v[3], f), x, y, r, \+
vv7 + 1,\n        v[4]);\n    if ii = 0 then error \"degree estimate w
as wrong\" end if;\n    v7 := (ldegree(ii, x) - v[2])/v3;\n    r := `a
lgcurves/v_ext_m`(\n        `algcurves/g_factors`(tcoeff(ii, x), y, v[
4]), y);\n    for i in r do res := res union `algcurves/lift_exp`([\n \+
       v[1] + x^v[2]*i[1], v[2] + 1, v[3], [op(i[3]), op(v[4])], i[2],
\n        v[6]*i[4], v7, [op(v[8]), [op(1 .. 4, v)]]], f, x, y)\n    e
nd do;\n    if add(i[5]*i[6]*degree(i[3], x)/(v[6]*v3), i = res) <>\n \+
   degree(tcoeff(ii, x), y) then error \"found wrong number of expansi
ons\"\n    end if;\n    if v[5] = degree(tcoeff(ii, x), y) then\n     \+
   if ldegree(ii, x) <> vv7 then error \"degree estimate was wrong\"\n
        end if;\n        return res\n    end if;\n    ii := collect(ii
, y);\n    ii := add(`algcurves/normal_tcoeff`(coeff(ii, y, i), x)*y^i
,\n        i = 0 .. degree(ii, y));\n    np := `algcurves/Newtonpolygo
n`(ii, x, y);\n    if nops(np) = 2 and np[1][3] = 0 then\n        erro
r \"found wrong number of expansions\"\n    end if;\n    for j in np d
o\n        if 2 < nops(j) and 0 < j[3] and j[3] < 1 then\n            \+
r := `algcurves/g_factors`(j[4], x, v[4]);\n            r := `algcurve
s/v_ext_m`(r, x);\n            for i in r do\n                j3 := j[
3] - v[2];\n                ext := [op(i[3]), op(v[4])];\n            \+
    n := mods(1/numer(j3), denom(j3));\n                ram := i[1]^n*
x^denom(j3);\n                a := v[2]*denom(j3) - numer(j[3]);\n    \+
            res := res union `algcurves/lift_exp`([collect(\n         \+
           subs(x = ram, v[1])\n                     + x^a*i[1]^((1 - \+
n*numer(j3))/denom(j3)), x, normal),\n                    a + 1, norma
l(subs(x = ram, v[3])), ext, i[2],\n                    v[6]*i[4],\n  \+
                  (j[2] - j[1]*j[3] - a/degree(ram, x))/degree(v[3], x
),\n                    [op(v[8]), [op(1 .. 4, v)]]], f, x, y)\n      \+
      end do\n        end if\n    end do;\n    res\nend proc:" }}}
{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 121 "A:=(x^2+y)^2*(x^2-y)+a*x*y^
3+b*y^4+c*x^3*y^2+d*x^2*y^3+e*x*y^4+f*y^5+g*x^5*y+h*x^4*y^2+j*x^3*y^3+
k*x^2*y^4+l*x*y^5+m*y^6;" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#>%\"AG,<*&
),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"
\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(%\"cGF-)F+F4F-)F.F,F-F-*(%\"dGF-F*F-F3F-
F-*(%\"eGF-F+F-F7F-F-*&%\"fGF-)F.\"\"&F-F-*(%\"gGF-)F+FDF-F.F-F-*(%\"h
GF-)F+F8F-F<F-F-*(%\"jGF-F;F-F3F-F-*(%\"kGF-F*F-F7F-F-*(%\"lGF-F+F-FCF
-F-*&%\"mGF-)F.\"\"'F-F-" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 528 "defi
ne polynomial [1] Having three segments where the slope is -2 is just \+
flat out nasty because we will have three different roots.  We break t
his into two cases: all three are the same, two of the roots are the s
ame and one is different.  If all three are different then the jets co
mpletely split and there are no more cases to consider.  So, in this c
ase, by substituting in the proper values for the coefficients of the \+
terms that are represented by points on the Polygon, we ensure that tw
o of the three roots are the same." }}}{EXCHG {PARA 0 "" 0 "" {TEXT 
-1 0 "" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 19 "puiseux(A,x=0,y,0
);" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,**&%\"mG\"\"\")%#
_ZG\"\"$F*F**&%\"fGF*)F,\"\"#F*F*F*!\"\"*&%\"bGF*F,F*F**$)%\"xGF1F*,&*
(\"\")F2,(%\"gGF*%\"aGF*%\"cGF2F-*&F7F*,(*&F1F2F<F*F**&F1F2F=F*F**&F1F
2F>F*F2F2#\"\"&F1F***\"\"%F2F;F1F7F1F@!\"#F2" }}}{EXCHG {PARA 0 "" 0 "
" {TEXT -1 15 "numerator=0 [2]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 
1 0 18 "A1:=eval(A,c=a+g);" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#>%#A1G,<
*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.
\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF-F-)F+F4F-)F.F,F-F-*(%\"dG
F-F*F-F3F-F-*(%\"eGF-F+F-F7F-F-*&%\"fGF-)F.\"\"&F-F-*(F;F-)F+FEF-F.F-F
-*(%\"hGF-)F+F8F-F=F-F-*(%\"jGF-F<F-F3F-F-*(%\"kGF-F*F-F7F-F-*(%\"lGF-
F+F-FDF-F-*&%\"mGF-)F.\"\"'F-F-" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 
29 "reevaluate the polynomial [3]" }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 20 "puiseux(A1,x=0,y,0);" }}{PARA 0 "> " 0 "" {MPLTEXT 1 
0 0 "" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,**&%\"mG\"\"\"
)%#_ZG\"\"$F*F**&%\"fGF*)F,\"\"#F*F*F*!\"\"*&%\"bGF*F,F*F**$)%\"xGF1F*
,&F5F2*&)F7F-F*-F%6#,,*&F1F*F0F*F**&,&%\"aGF*%\"gGF2F*F,F*F*%\"hGF*F4F
*%\"dGF2F*F*" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 13 "discrim=0 [4]" }}
}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 34 "discrim(2*_Z^2+(a-g)*_Z+h+b
-d,_Z);" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#,.*&\"\")\"\"\"%\"dGF&F&*&F
%F&%\"hGF&!\"\"*&F%F&%\"bGF&F**(\"\"#F&%\"gGF&%\"aGF&F**$)F/F.F&F&*$)F
0F.F&F&" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 11 "solve(%,d);" }}
{PARA 11 "" 1 "" {XPPMATH 20 "6#,,*&\"\")!\"\"%\"gG\"\"#F&%\"hG\"\"\"%
\"bGF**(\"\"%F&F'F*%\"aGF*F**&F%F&F.F(F&" }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 17 "A2:=eval(A1,d=%);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#
>%#A2G,<*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF
-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF-F-)F+F4F-)F.F,F-F
-*(,,*&\"\")F0F;F,F0%\"hGF-F6F-*(F8F0F;F-F2F-F-*&FAF0F2F,F0F-F*F-F3F-F
-*(%\"eGF-F+F-F7F-F-*&%\"fGF-)F.\"\"&F-F-*(F;F-)F+FJF-F.F-F-*(FBF-)F+F
8F-F=F-F-*(%\"jGF-F<F-F3F-F-*(%\"kGF-F*F-F7F-F-*(%\"lGF-F+F-FIF-F-*&%
\"mGF-)F.\"\"'F-F-" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevaluate \+
polynomial [3]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puiseux(A
2,x=0,y,0);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#<%,(*(\"*caVo#!\"\",6*&
)%\"aG\"\"#\"\"\"%\"gGF-F'*(\"\"&F-)F.F,F-F+F-F-*$)F+\"\"$F-F'*&F4F-)F
.F4F-F'*&\"#kF-%\"eGF-F-*&F8F-%\"jGF-F'*(\"#;F-%\"hGF-F+F-F'*(F=F-F>F-
F.F-F-*(F=F-%\"bGF-F+F-F-*(F=F-FAF-F.F-F'\"\"%*&%\"xGF-,6*(\"$G\"F'F+F
,F.F-F-**F0F-FHF'F.F,F+F-F'*&FHF'F+F4F-*(F4F-FHF'F.F4F-*&F,F'F9F-F'*&F
,F'F;F-F-*(\"\")F'F>F-F+F-F-*(FOF'F>F-F.F-F'*(FOF'FAF-F+F-F'*(FOF'FAF-
F.F-F-F'#\"\"(F,F-*,\"(3')Q)F'F(F4,&F+F-F.F'F-FEF4FF!\"$F-**\"&%Q;F'F(
F,FEF,FF!\"#F'-%'RootOfG6#,**&%\"mGF-)%#_ZGF4F-F-*&%\"fGF-)F]oF,F-F-F-
F'*&FAF-F]oF-F-*$)FEF,F-" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 15 "numer
ator=0 [2]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 97 "solve(1/128*a
^2*g-5/128*g^2*a+1/128*a^3+3/128*g^3-1/2*e+1/2*j+1/8*h*a-1/8*h*g-1/8*b
*a+1/8*b*g,h);" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#,$*(\"#;!\"\",2*&)%
\"aG\"\"#\"\"\"%\"gGF,F&*(\"\"&F,)F-F+F,F*F,F,*$)F*\"\"$F,F&*&F3F,)F-F
3F,F&*&\"#kF,%\"eGF,F,*&F7F,%\"jGF,F&*(F%F,%\"bGF,F*F,F,*(F%F,F<F,F-F,
F&F,,&F*F,F-F&F&F," }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 17 "A3:=e
val(A2,h=%);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#>%#A3G,<*&),&*$)%\"xG
\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%
\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0
*(\"#;F0,2*&)F2F,F-F;F-F0*(\"\"&F-)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F
-F0*&\"#kF-%\"eGF-F-*&FOF-%\"jGF-F0*(FCF-F6F-F2F-F-*(FCF-F6F-F;F-F0F-,
&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F-*&FAF0F2F,F0F-F*F-F3F-F-*(FPF-F+F-F7F
-F-*&%\"fGF-)F.FHF-F-*(F;F-)F+FHF-F.F-F-*,FCF0FDF-FUF0F+F8F.F,F-*(FRF-
F<F-F3F-F-*(%\"kGF-F*F-F7F-F-*(%\"lGF-F+F-FenF-F-*&%\"mGF-)F.\"\"'F-F-
" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevaluate polynomial [2]" }}
}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puiseux(A3,x=0,y,0);" }}
{PARA 12 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,**&%\"mG\"\"\")%#_ZG\"
\"$F*F**&%\"fGF*)F,\"\"#F*F*F*!\"\"*&%\"bGF*F,F*F*,(*$)%\"xGF1F*F2*&)F
8F-F*,&*&\"\"%F2%\"aGF*F2*&F=F2%\"gGF*F*F*F**&)F8F=F*-F%6#,L*&,&*&\"$G
\"F*F>F*F**&FIF*F@F*F2F*F0F*F**&,.*(\"#SF*)F@F1F*F>F*F**&\"\")F*)F@F-F
*F2*&\"#CF*)F>F-F*F**&\"$c#F*%\"eGF*F**&FWF*%\"jGF*F2*(\"#cF*)F>F1F*F@
F*F2F*F,F*F**(\"#;F*FZF*FgnF*F2**\"#7F*F4F*F>F*FOF*F***\"#KF*FZF*F@F*F
>F*F***F[oF*F4F*FgnF*F@F*F2*$)F>\"\"&F*F**(F=F*F4F*FUF*F**(F=F*F4F*FRF
*F2*(F]oF*FXF*FgnF*F**(F]oF*FXF*FOF*F**(F=F*)F>F=F*F@F*F2*(\"\"'F*FUF*
FOF*F**(F=F*FgnF*FRF*F2*&)F@F=F*F>F*F**(\"#kF*%\"kGF*F>F*F**(FinF*FZF*
FOF*F2*(F^pF*F/F*F>F*F2*(F^pF*F/F*F@F*F**(F^pF*F_pF*F@F*F2**F^pF*FXF*F
>F*F@F*F2F*F*F6" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 13 "discrim=0 [4]
" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 237 "discrim((128*a-128*g)*
_Z^2+(40*g^2*a-8*g^3+24*a^3+256*e-256*j-56*a^2*g)*_Z-16*j*a^2+12*b*a*g
^2+32*j*g*a-12*b*a^2*g+a^5+4*b*a^3-4*b*g^3+32*e*a^2+32*e*g^2-4*a^4*g+6
*a^3*g^2-4*a^2*g^3+g^4*a+64*k*a-16*j*g^2-64*f*a+64*f*g-64*k*g-64*e*a*g
,_Z);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#,fn**\"&Ob'\"\"\"%\"kGF&%\"aG
F&%\"gGF&F&**F%F&%\"fGF&F(F&F)F&!\"\"**\"&)G7F&%\"bGF&)F(\"\"#F&)F)F1F
&F,**\"%#>)F&F/F&F(F&)F)\"\"$F&F&**\"%'4%F&%\"jGF&F2F&F(F&F&**F4F&F/F&
)F(F6F&F)F&F&**F8F&F9F&F0F&F)F&F&*(F8F&F9F&F;F&F,*(\"$G\"F&)F(\"\"&F&F
)F&F,*(\"%[?F&F/F&)F(\"\"%F&F,*(FCF&F/F&)F)FEF&F,*(F8F&%\"eGF&F;F&F,*(
F.F&FIF&F5F&F&*(\"#kF&FDF&F2F&F,*(\"$c#F&F;F&F5F&F&*(FLF&F0F&FGF&F,*(F
?F&)F)FAF&F(F&F,*&FLF&)F(\"\"'F&F&*(\"&oF$F&F'F&F0F&F,*(F8F&F9F&F5F&F,
*(FVF&F+F&F0F&F&*(FVF&F+F&F2F&F&*(FVF&F'F&F2F&F,**\"&![?F&FIF&F0F&F)F&
F&**\"&s'GF&FIF&F2F&F(F&F,*(\"'s58F&FIF&F9F&F,*&FLF&)F)FTF&F&*&F%F&)FI
F1F&F&*&F%F&)F9F1F&F&" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 11 "so
lve(%,k);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#,$*(\"$7&!\"\",V**\"%C5\"
\"\"%\"fGF*%\"aGF*%\"gGF*F&**\"$#>F*%\"bGF*)F,\"\"#F*)F-F2F*F&**\"$G\"
F*F0F*F,F*)F-\"\"$F*F***\"#kF*%\"jGF*F3F*F,F*F***F5F*F0F*)F,F7F*F-F*F*
**F9F*F:F*F1F*F-F*F**(F9F*F:F*F<F*F&*(F2F*)F,\"\"&F*F-F*F&*(\"#KF*F0F*
)F,\"\"%F*F&*(FCF*F0F*)F-FEF*F&*(F9F*%\"eGF*F<F*F&*(F/F*FIF*F6F*F**&FD
F*F3F*F&*(FEF*F<F*F6F*F**&F1F*FGF*F&*(F2F*)F-FAF*F,F*F&*$)F,\"\"'F*F**
(F9F*F:F*F6F*F&*(F%F*F+F*F1F*F**(F%F*F+F*F3F*F***\"$?$F*FIF*F1F*F-F*F*
**\"$[%F*FIF*F3F*F,F*F&*(\"%[?F*FIF*F:F*F&*$)F-FRF*F**&F)F*)FIF2F*F**&
F)F*)F:F2F*F*F*,(*(F2F*F-F*F,F*F&*$F3F*F**$F1F*F*F&F*" }}}{EXCHG 
{PARA 0 "> " 0 "" {MPLTEXT 1 0 17 "A4:=eval(A3,k=%);" }}{PARA 12 "" 1 
"" {XPPMATH 20 "6#>%#A4G,<*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F
.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF
-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0,2*&)F2F,F-F;F-F0*(\"\"&
F-)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F-F0*&\"#kF-%\"eGF-F-*&FOF-%\"jGF
-F0*(FCF-F6F-F2F-F-*(FCF-F6F-F;F-F0F-,&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F
-*&FAF0F2F,F0F-F*F-F3F-F-*(FPF-F+F-F7F-F-*&%\"fGF-)F.FHF-F-*(F;F-)F+FH
F-F.F-F-*,FCF0FDF-FUF0F+F8F.F,F-*(FRF-F<F-F3F-F-*,\"$7&F0,V**\"%C5F-FZ
F-F2F-F;F-F0**\"$#>F-F6F-FFF-FIF-F0**\"$G\"F-F6F-F2F-FMF-F-**FOF-FRF-F
IF-F2F-F-**FboF-F6F-FKF-F;F-F-**FOF-FRF-FFF-F;F-F-*(FOF-FRF-FKF-F0*(F,
F-)F2FHF-F;F-F0*(\"#KF-F6F-)F2F8F-F0*(FjoF-F6F-)F;F8F-F0*(FOF-FPF-FKF-
F0*(F`oF-FPF-FMF-F-*&F[pF-FIF-F0*(F8F-FKF-FMF-F-*&FFF-F]pF-F0*(F,F-)F;
FHF-F2F-F0*$)F2\"\"'F-F-*(FOF-FRF-FMF-F0*(F[oF-FZF-FFF-F-*(F[oF-FZF-FI
F-F-**\"$?$F-FPF-FFF-F;F-F-**\"$[%F-FPF-FIF-F2F-F0*(\"%[?F-FPF-FRF-F0*
$)F;FgpF-F-*&F^oF-)FPF,F-F-*&F^oF-)FRF,F-F-F-,(*(F,F-F;F-F2F-F0*$FIF-F
-*$FFF-F-F0F+F,F.F8F-*(%\"lGF-F+F-FenF-F-*&%\"mGF-)F.FgpF-F-" }}}
{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevaluate polynomial [3]" }}}
{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puiseux(A4,x=0,y,0);" }}
{PARA 12 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,**&%\"mG\"\"\")%#_ZG\"
\"$F*F**&%\"fGF*)F,\"\"#F*F*F*!\"\"*&%\"bGF*F,F*F**$)%\"xGF1F*,***\"5K
K5>u9)[$*o$F2,bp**\"%[?F*F4F*)%\"gGF1F*%\"eGF*F***F=F*F4F*F>F*%\"jGF*F
2*,\"%'4%F*%\"aGF*F4F*F@F*F?F*F2**\"$G\"F*)FEF-F*F?F*FBF*F***\"$c#F*F>
F*)FEF1F*F@F*F***F=F*F@F*FEF*FBF*F2**FGF*FEF*)F?F-F*FBF*F2**\"&S-\"F*F
@F*F?F*FBF*F***\"$%QF*FHF*F?F*F@F*F2**FJF*F>F*FKF*FBF*F2**FRF*FEF*FNF*
F@F*F**,FDF*FEF*F4F*FBF*F?F*F**(\"\"(F*)FE\"\"&F*F>F*F**&)FE\"\"%F*FNF
*F2*(\"#6F*FHF*)F?FfnF*F2*&)FE\"\"'F*F?F*F2*(FYF*)F?FYF*FKF*F**(FYF*FE
F*)F?F\\oF*F**(\"$?$F*FinF*F@F*F2*(\"$#>F*FinF*FBF*F**(\"#kF*FenF*F@F*
F**(FfoF*FenF*FBF*F**(\"%sIF*)F@F1F*FEF*F**(\"%orF*FjoF*F?F*F2*(\"%C5F
*)FBF1F*FEF*F2*(FioF*F_pF*F?F*F2*&F-F*)F?FWF*F2*$)FEFWF*F2**FioF*F/F*F
KF*F?F*F***FioF*F/F*FEF*F>F*F2**FGF*F4F*FHF*F>F*F***FGF*F4F*FKF*FNF*F*
**FdoF*F4F*FEF*FinF*F2**FdoF*F4F*FenF*F?F*F2*(FfoF*F4F*FXF*F**(FfoF*F4
F*F^oF*F**(F^pF*F/F*FHF*F2*(F^pF*F/F*FNF*F***\"%#>)F*FEF*%\"lGF*F?F*F*
*(FDF*FKF*FaqF*F2*(FDF*FaqF*F>F*F2**F=F*FKF*F4F*F@F*F***F=F*FKF*F4F*FB
F*F2FY,(*(F1F*F?F*FEF*F2*$F>F*F**$FKF*F*!\"&,$**F`qF*F7F*F;F2FfqF*F2#
\"\"*F1F2**\"#KF2,.*(FWF*FKF*F?F*F2*(FYF*F>F*FEF*F**$FNF*F2*&F-F*FHF*F
**&F`rF*F@F*F**&F`rF*FBF*F2F*,&FEF*F?F2F2F7FfnF2**FfnF2FhrF2FfqF*F7F-F
2F5F2" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 15 "numerator=0 [2]" }}}
{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 482 "solve(2048*b*g^2*e-2048*b*g
^2*j-4096*a*b*e*g+128*a^3*g*j+256*g^2*a^2*e-2048*e*a*j-128*a*g^3*j+102
40*e*g*j-384*a^3*g*e-256*g^2*a^2*j+384*a*g^3*e+4096*a*b*j*g+7*a^5*g^2-
a^4*g^3-11*a^3*g^4-a^6*g+5*g^5*a^2+5*a*g^6-320*g^4*e+192*g^4*j+64*a^4*
e+64*a^4*j+3072*e^2*a-7168*e^2*g-1024*j^2*a-3072*j^2*g-3*g^7-a^7+3072*
f*a^2*g-3072*f*a*g^2+128*b*a^3*g^2+128*b*a^2*g^3-192*b*a*g^4-192*b*a^4
*g+64*b*a^5+64*b*g^5-1024*f*a^3+1024*f*g^3+8192*a*l*g-4096*a^2*l-4096*
l*g^2+2048*a^2*b*e-2048*a^2*b*j,l);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6
#,$*(\"%'4%!\"\",\\p**\"%[?\"\"\"%\"bGF*)%\"gG\"\"#F*%\"eGF*F***F)F*F+
F*F,F*%\"jGF*F&*,F%F*%\"aGF*F+F*F/F*F-F*F&**\"$G\"F*)F3\"\"$F*F-F*F1F*
F***\"$c#F*F,F*)F3F.F*F/F*F***F)F*F/F*F3F*F1F*F&**F5F*F3F*)F-F7F*F1F*F
&**\"&S-\"F*F/F*F-F*F1F*F***\"$%QF*F6F*F-F*F/F*F&**F9F*F,F*F:F*F1F*F&*
*FAF*F3F*F=F*F/F*F**,F%F*F3F*F+F*F1F*F-F*F**(\"\"(F*)F3\"\"&F*F,F*F**&
)F3\"\"%F*F=F*F&*(\"#6F*F6F*)F-FKF*F&*&)F3\"\"'F*F-F*F&*(FHF*)F-FHF*F:
F*F**(FHF*F3F*)F-FQF*F**(\"$?$F*FNF*F/F*F&*(\"$#>F*FNF*F1F*F**(\"#kF*F
JF*F/F*F**(FenF*FJF*F1F*F**(\"%sIF*)F/F.F*F3F*F**(\"%orF*FinF*F-F*F&*(
\"%C5F*)F1F.F*F3F*F&*(FhnF*F^oF*F-F*F&*&F7F*)F-FFF*F&*$)F3FFF*F&**FhnF
*%\"fGF*F:F*F-F*F***FhnF*FeoF*F3F*F,F*F&**F5F*F+F*F6F*F,F*F***F5F*F+F*
F:F*F=F*F***FYF*F+F*F3F*FNF*F&**FYF*F+F*FJF*F-F*F&*(FenF*F+F*FGF*F**(F
enF*F+F*FSF*F**(F]oF*FeoF*F6F*F&*(F]oF*FeoF*F=F*F***F)F*F:F*F+F*F/F*F*
**F)F*F:F*F+F*F1F*F&F*,(*(F.F*F-F*F3F*F&*$F,F*F**$F:F*F*F&F*" }}}
{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 17 "A5:=eval(A4,l=%);" }}{PARA 
12 "" 1 "" {XPPMATH 20 "6#>%#A5G,<*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F
-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2
F-%\"gGF-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0,2*&)F2F,F-F;F-F
0*(\"\"&F-)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F-F0*&\"#kF-%\"eGF-F-*&FO
F-%\"jGF-F0*(FCF-F6F-F2F-F-*(FCF-F6F-F;F-F0F-,&F2F-F;F0F0F-F6F-*(F8F0F
;F-F2F-F-*&FAF0F2F,F0F-F*F-F3F-F-*(FPF-F+F-F7F-F-*&%\"fGF-)F.FHF-F-*(F
;F-)F+FHF-F.F-F-*,FCF0FDF-FUF0F+F8F.F,F-*(FRF-F<F-F3F-F-*,\"$7&F0,V**
\"%C5F-FZF-F2F-F;F-F0**\"$#>F-F6F-FFF-FIF-F0**\"$G\"F-F6F-F2F-FMF-F-**
FOF-FRF-FIF-F2F-F-**FboF-F6F-FKF-F;F-F-**FOF-FRF-FFF-F;F-F-*(FOF-FRF-F
KF-F0*(F,F-)F2FHF-F;F-F0*(\"#KF-F6F-)F2F8F-F0*(FjoF-F6F-)F;F8F-F0*(FOF
-FPF-FKF-F0*(F`oF-FPF-FMF-F-*&F[pF-FIF-F0*(F8F-FKF-FMF-F-*&FFF-F]pF-F0
*(F,F-)F;FHF-F2F-F0*$)F2\"\"'F-F-*(FOF-FRF-FMF-F0*(F[oF-FZF-FFF-F-*(F[
oF-FZF-FIF-F-**\"$?$F-FPF-FFF-F;F-F-**\"$[%F-FPF-FIF-F2F-F0*(\"%[?F-FP
F-FRF-F0*$)F;FgpF-F-*&F^oF-)FPF,F-F-*&F^oF-)FRF,F-F-F-,(*(F,F-F;F-F2F-
F0*$FIF-F-*$FFF-F-F0F+F,F.F8F-*,\"%'4%F0,\\p**F`qF-F6F-FIF-FPF-F-**F`q
F-F6F-FIF-FRF-F0*,F\\rF-F2F-F6F-FPF-F;F-F0**FboF-FKF-F;F-FRF-F-**\"$c#
F-FIF-FFF-FPF-F-**F`qF-FPF-F2F-FRF-F0**FboF-F2F-FMF-FRF-F0**\"&S-\"F-F
PF-F;F-FRF-F-**\"$%QF-FKF-F;F-FPF-F0**FcrF-FIF-FFF-FRF-F0**FirF-F2F-FM
F-FPF-F-*,F\\rF-F2F-F6F-FRF-F;F-F-*(\"\"(F-FhoF-FIF-F-*&F[pF-FMF-F0*(
\"#6F-FKF-F]pF-F0*&FfpF-F;F-F0*(FHF-FdpF-FFF-F-*(FHF-F2F-FbqF-F-*(F\\q
F-F]pF-FPF-F0*(F`oF-F]pF-FRF-F-*(FOF-F[pF-FPF-F-*(FOF-F[pF-FRF-F-*(\"%
sIF-FdqF-F2F-F-*(\"%orF-FdqF-F;F-F0*(F^oF-FfqF-F2F-F0*(FjsF-FfqF-F;F-F
0*&F4F-)F;F^sF-F0*$)F2F^sF-F0**FjsF-FZF-FFF-F;F-F-**FjsF-FZF-F2F-FIF-F
0**FboF-F6F-FKF-FIF-F-**FboF-F6F-FFF-FMF-F-**F`oF-F6F-F2F-F]pF-F0**F`o
F-F6F-F[pF-F;F-F0*(FOF-F6F-FhoF-F-*(FOF-F6F-FdpF-F-*(F^oF-FZF-FKF-F0*(
F^oF-FZF-FMF-F-**F`qF-FFF-F6F-FPF-F-**F`qF-FFF-F6F-FRF-F0F-FgqF0F+F-F.
FHF-*&%\"mGF-)F.FgpF-F-" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reeval
uate polynomial [3]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puis
eux(A5,x=0,y,0);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,**&
%\"mG\"\"\")%#_ZG\"\"$F*F**&%\"fGF*)F,\"\"#F*F*F*!\"\"*&%\"bGF*F,F*F**
$)%\"xGF1F*,*F5F2*&)F7F-F*,&*&\"\"%F2%\"aGF*F2*&F=F2%\"gGF*F*F*F**(F7F
=,.*(\"\"(F*)F>F1F*F@F*F**(\"\"&F*)F@F1F*F>F*F2*$)F@F-F*F**&F-F*)F>F-F
*F2*&\"#KF*%\"eGF*F2*&FNF*%\"jGF*F*F*,&*&FNF*F>F*F**&FNF*F@F*F2F2F**&)
F7FGF*-F%6#,`u**\"%_FF*)F@FGF*F>F*FOF*F2**\"%K))F*FLF*FJF*FOF*F2*(\"&/
$)*F*)FOF1F*FQF*F2**\"&#*H\"F*)F>FGF*FOF*F@F*F2**\"&OV\"F*F4F*)F@F=F*F
QF*F***F`oF*F4F*FaoF*FOF*F2*(\"&[w#F*F[oF*FJF*F***\"%sIF*F/F*F>F*FaoF*
F**(\"#6F*)F@\"\")F*F>F*F2*(\"%?6F*)F@\"\"'F*FOF*F***FfoF*F/F*)F>F=F*F
@F*F**(\"&oF$F*F)F*FJF*F2*(\"$*pF*)F>FjoF*F@F*F2**\"%[?F*F/F*FEF*FJF*F
2**FgpF*F/F*FLF*FHF*F2**\"%))=F*F4F*FfnF*FEF*F**,\"&GP(F*F4F*FHF*FEF*F
OF*F2*,F\\qF*F4F*FHF*FEF*FQF*F***\"&?2$F*FJF*FOF*FQF*F2**FdoF*F[oF*FEF
*F@F*F2*(\"#'*F*)F@FDF*FEF*F2*,\"&K%=F*FHF*F>F*FOF*FQF*F2*,\"'C!H\"F*F
EF*F@F*FQF*FOF*F**(\"%m=F*FaoF*F^oF*F**(FdoF*F[oF*FLF*F***\"&S5\"F*F4F
*FJF*F`pF*F***\"%+sF*F4F*FaoF*FLF*F2**\"&S-\"F*F4F*F`pF*FOF*F2**F`rF*F
4F*F`pF*FQF*F**(\"%'p\"F*FHF*)F>FDF*F**(FjnF*FOF*)FQF1F*F**,\"&c]%F*F4
F*FLF*FQF*F@F*F2*(\"$C%F*F]pF*FLF*F**(\"%!o$F*FOF*)F>F^pF*F**(\"%Y5F*F
fnF*F`pF*F2*(\"%kAF*FJF*F]sF*F2**\"$C#F*F4F*F]pF*F>F*F***\"&O\">F*F^oF
*F@F*FQF*F***\"'w85F*FEF*F@F*FfrF*F2*(\"$g\"F*F4F*FcqF*F2**\"%)[$F*FEF
*FaoF*FOF*F***\"%GtF*FEF*FaoF*FQF*F2*(\"$k)F*FQF*F]pF*F2*(FfoF*FfrF*FJ
F*F**&\"$@\"F*)F>\"\"*F*F**&FbpF*)FOF-F*F**&FdtF*)F@FdtF*F**&FbpF*)FQF
-F*F2*(\"&CA&F*FfrF*FLF*F**(\"%g\\F*FQF*F]sF*F2**FbpF*F/F*FHF*FOF*F2**
FbpF*F/F*FHF*FQF*F***FbpF*F/F*FEF*FOF*F2**FbpF*F/F*FEF*FQF*F**,\"&Ob'F
*F/F*F>F*F@F*FQF*F2*,FduF*F/F*F>F*F@F*FOF*F**,FduF*F4F*FOF*FQF*F@F*F**
*FbpF*F4F*F[oF*F@F*F2**FbpF*F4F*FfrF*F@F*F2*,FduF*F>F*F4F*FOF*FQF*F2**
FjnF*FEF*F)F*F@F*F2**FjnF*F>F*F)F*FHF*F***FbpF*F>F*F4F*F[oF*F***FbpF*F
>F*F4F*FfrF*F**(FbpF*FLF*F)F*F**,\"&[K&F*F4F*FJF*FOF*F>F*F**,F`vF*F4F*
FJF*FQF*F>F*F2**\"&3y#F*F`pF*FHF*FQF*F2**\"&s!>F*FLF*FJF*FQF*F***\"%;O
F*F4F*F]sF*F@F*F***\"&)G;F*F`pF*FHF*FOF*F***\"&s)zF*FLF*FQF*FOF*F2*&,J
*&\"%KcF*F]sF*F**&\"$7&F*F]pF*F***\"'#*H@F*FQF*FHF*F>F*F2*(\"&wX#F*F^o
F*F@F*F2*(\"&ko$F*FLF*FJF*F2**\"')o9\"F*FOF*FHF*F>F*F**(\"&?>)F*FOF*FL
F*F***\"'C-=F*FOF*FEF*F@F*F2*(\"&'\\UF*F`pF*FHF*F***\"'G&y#F*FQF*FEF*F
@F*F**(\"&'*o\"F*FEF*FaoF*F**(\"&%Q;F*FOF*FJF*F2*(FexF*F4F*F`pF*F2**Fd
uF*F4F*F>F*FJF*F**(FiwF*FQF*FLF*F2*(\"&_\"\\F*FQF*FJF*F**(\"%'4%F*FfnF
*F>F*F2**FduF*F4F*FLF*F@F*F***FjnF*F4F*FEF*FHF*F2*(FexF*F4F*FaoF*F2F*F
,F*F**(\"%C5F*F/F*F^oF*F2*&,**(\"'3m>F*FEF*F@F*F2*&FduF*FJF*F2*&FduF*F
LF*F**(FeyF*FHF*F>F*F*F*F0F*F**(FayF*F/F*FfnF*F2**\"%+))F*F4F*FHF*F^oF
*F2*,FhrF*F4F*FLF*FOF*F@F*F***FdoF*FHF*F>F*F[oF*F2**FenF*FfnF*F>F*FQF*
F***\"&!3YF*FHF*F>F*FfrF*F**(\"$3'F*F4F*FdrF*F2F*F*" }}}{EXCHG {PARA 
0 "" 0 "" {TEXT -1 13 "discrim=0 [4]" }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 1414 "discrim(-2752*g^5*a*e-8832*a^3*g^3*e-98304*e^2*j-12
992*a^5*e*g+14336*b*g^4*j-14336*b*g^4*e+27648*e^2*g^3+3072*f*a*g^4-11*
g^8*a+1120*g^6*e+3072*f*a^4*g-32768*m*g^3-699*a^8*g-2048*f*a^2*g^3-204
8*f*a^3*g^2+1888*b*g^5*a^2-73728*b*g^2*a^2*e+73728*b*g^2*a^2*j-30720*g
^3*e*j-27648*e^2*a^2*g-96*g^7*a^2-18432*g^2*a*e*j+129024*a^2*g*j*e+186
6*g^4*a^5+27648*e^2*a^3+11040*b*g^3*a^4-7200*b*g^4*a^3-10240*b*a^4*e+1
0240*b*a^4*j+1696*g^2*a^7+98304*e*j^2-45056*b*a^3*j*g+424*g^6*a^3+3680
*e*a^6-1046*g^5*a^4-2264*g^3*a^6+224*b*g^6*a+19136*a^5*g*j-101376*a^2*
g*j^2-160*b*g^7+3488*a^2*g^4*e-7328*a^2*g^4*j-864*j*g^6+3072*j^2*g^3+1
21*a^9+32768*e^3+9*g^9-32768*j^3+52224*j^2*a^3-4960*j*a^6-32768*f*g^2*
e+32768*f*g^2*j-32768*f*a^2*e+32768*f*a^2*j-65536*f*a*g*j+65536*f*a*g*
e+65536*b*e*j*g-32768*b*e^2*g-32768*b*j^2*g-65536*a*b*e*j-98304*a^2*m*
g+98304*a*m*g^2+32768*a*b*e^2+32768*a*b*j^2+32768*a^3*m+53248*b*g^3*e*
a-53248*b*g^3*j*a-27808*a^4*g^2*j+19072*a^3*g^3*j+3616*b*a^6*g+16288*a
^4*g^2*e-79872*a^3*j*e+(5632*a^6+512*g^6-212992*j*g^2*a-24576*a^5*g-36
864*a^3*g^3+114688*e*g^2*a+81920*e*a^3-180224*e*a^2*g+42496*a^4*g^2+27
8528*j*a^2*g+16896*a^2*g^4-16384*e*g^3-16384*b*a^4+65536*b*a*g^3-11468
8*j*a^3+49152*j*g^3-4096*g^5*a+65536*b*a^3*g-98304*b*a^2*g^2-16384*b*g
^4)*_Z-1024*f*a^5+(-196608*a^2*g-65536*g^3+65536*a^3+196608*g^2*a)*_Z^
2-1024*f*g^5-8800*b*g^2*a^5+45056*b*a^3*e*g-27648*g^2*a*e^2+2752*g^5*a
*j+46080*g^2*a*j^2-608*b*a^7,_Z);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#,
$*(\"')GC&\"\"\",bz**\"&_2\"F&)%\"bG\"\"#F&)%\"aG\"\"&F&)%\"gGF,F&!\"
\"**\"&?z\"F&F*F&)F.\"\"%F&)F1\"\"$F&F&**F4F&F*F&)F.F8F&)F1F6F&F2**F)F
&F*F&)F.F,F&)F1F/F&F&**\"%%e$F&F*F&F.F&)F1\"\"'F&F2*&F/F&)F1\"#6F&F&*.
\"&/$)*F&F+F&F0F&%\"eGF&%\"jGF&F.F&F2*(\"#DF&F=F&)F1\"\"*F&F&*(\"#!)F&
)F.\"\")F&FHF&F&*(\"%C5F&F-F&)FIF,F&F&*(\"&%Q;F&F=F&)FIF8F&F2*&FPF&F7F
&F&*(\"#UF&)F.FBF&F>F&F&*(\"#GF&F-F&FAF&F&*(\"#qF&F5F&)F1\"\"(F&F2*(\"
#SF&)F.F[oF&F;F&F2*(\"#5F&)F.FMF&F0F&F&*(\"#;F&FPF&FIF&F2*(\"#CF&F:F&)
F1FQF&F&*(F8F&)F.F`oF&F1F&F2*(FSF&F-F&)FHF,F&F&*(FVF&F=F&)FHF8F&F&*(\"
$O$F&FfoF&FIF&F2*(\"&OV\"F&F>F&FjoF&F&**\"&_\"\\F&F=F&FjoF&FIF&F2**\"%
#>)F&F=F&FTF&F7F&F&**\"%/BF&F=F&FAF&FHF&F&**\"$'*)F&F=F&FAF&FIF&F2**\"
&Wt&F&F=F&FjoF&F7F&F&**FbpF&F=F&FTF&FHF&F&**\"$7&F&FenF&F0F&FIF&F2**\"
$%QF&F-F&F7F&FIF&F2**\"$c#F&F^oF&F1F&FIF&F&**\"%WhF&F5F&F1F&FTF&F2**\"
$G\"F&FenF&F0F&FHF&F&**\"%'4%F&F-F&FIF&FHF&F2**\"%#z\"F&F-F&F7F&FHF&F&
**\"$S'F&F:F&F>F&FHF&F&**FSF&F:F&F>F&FIF&F2**FcqF&F:F&F0F&FTF&F&**\"%[
?F&F5F&FjoF&F1F&F&**F_qF&F^oF&FHF&F1F&F2**\"%SIF&F5F&F;F&FHF&F2**\"%g<
F&F5F&F;F&FIF&F&**\"&Cm#F&F:F&F0F&FjoF&F2**\"&oF$F&F1F&F.F&F\\pF&F2**F
hrF&F1F&F.F&FWF&F&**\"&g`\"F&F;F&F.F&FTF&F2*(\"$G&F&FfoF&FHF&F&*(FcqF&
F>F&FTF&F&*(FVF&F0F&FWF&F2*(FVF&F0F&F\\pF&F&*,\"&c]%F&F=F&F7F&FHF&FIF&
F2**F_rF&FjnF&F.F&FHF&F2**\"%_6F&FjnF&F.F&FIF&F&**\"&G\"[F&F;F&F.F&Fjo
F&F2**FbpF&F0F&FjoF&FIF&F2**FbpF&F0F&FTF&FHF&F&**\"&K%=F&F>F&FHF&FIF&F
2*,FGF&F1F&F.F&FjoF&FIF&F&*,FGF&F1F&F.F&FTF&FHF&F2*,\"&[K&F&F;F&F.F&FH
F&FIF&F&**FhpF&F+F&FAF&F:F&F&**\"%!G\"F&F+F&FjnF&F=F&F2**\"$s'F&F+F&F>
F&F5F&F&**FhpF&F+F&F7F&FenF&F&*,\"&![?F&F+F&F7F&F:F&FIF&F2*,\"&?2$F&F+
F&F;F&F=F&FIF&F&*,FGF&%\"fGF&F=F&F0F&FHF&F2*,\"&Ob'F&F[uF&F.F&F7F&FHF&
F&*,F]uF&F[uF&F:F&F1F&FHF&F&*,FcqF&F+F&F-F&FIF&F1F&F&*(FVF&%\"mGF&F>F&
F2*(FVF&F-F&FauF&F&*(F]qF&F[uF&FjnF&F2**F_rF&F+F&FenF&FIF&F2**\"'SQ;F&
FauF&F7F&F=F&F2**\"&?>)F&FauF&F;F&F.F&F&**FfuF&FauF&F0F&F:F&F&**FhuF&F
5F&FauF&F1F&F2**\"%3YF&F[uF&F>F&F=F&F2**\"%gDF&F[uF&FAF&F.F&F&**F^vF&F
[uF&F;F&F:F&F&**FcqF&F+F&FAF&FHF&F2**FgqF&F+F&FAF&FIF&F&**F^vF&F[uF&F5
F&F7F&F&**\"%o:F&F+F&F;F&F-F&F2*,\"&S9'F&F+F&F;F&FHF&F=F&F2*,FitF&F+F&
F>F&FHF&F.F&F&*,FfvF&F+F&F7F&FHF&F:F&F&*,F[tF&F+F&F>F&FIF&F.F&F2*,FcqF
&F+F&F-F&FHF&F1F&F&*,FitF&F+F&F5F&FHF&F0F&F2**\"$C'F&F+F&FfoF&F.F&F&**
\"$w\"F&F+F&F1F&FPF&F2**F\\vF&F[uF&F-F&F0F&F2**F^vF&F[uF&FenF&F1F&F&*(
F]qF&F[uF&F^oF&F2*(\"#[F&F+F&FaoF&F&*,F]uF&F[uF&F7F&FIF&F.F&F2*,FGF&F[
uF&F0F&FIF&F=F&F&*,F]uF&F[uF&F:F&FIF&F1F&F2*(\"$7\"F&F+F&FLF&F2**FVF&F
[uF&F;F&FHF&F2**FVF&F[uF&F;F&FIF&F&**FVF&F[uF&F5F&FHF&F2**FVF&F[uF&F5F
&FIF&F&**FVF&F+F&F7F&FjoF&F2**FVF&F+F&F7F&FTF&F2*,FbpF&F+F&F0F&FjoF&F.
F&F&*,FbpF&F+F&F0F&FTF&F.F&F&*,FhrF&F+F&F7F&FHF&FIF&F&**FVF&F+F&F:F&Fj
oF&F&**FVF&F+F&F:F&FTF&F&*,FbpF&F+F&F=F&FjoF&F1F&F2*,FbpF&F+F&F=F&FTF&
F1F&F2*,FhrF&F+F&F:F&FHF&FIF&F2*.FGF&F+F&F=F&FHF&FIF&F1F&F&*(F]qF&F*F&
F^oF&F2*(F]qF&F*F&FjnF&F&**F@F&F*F&FenF&F1F&F&*(\"#AF&)F1F`oF&F.F&F2*,
F`pF&F5F&F1F&FIF&FHF&F&F&,&F.F&F1F2F&F2" }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 10 "factor(%);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#,$*(\"'
)GC&\"\"\"),&%\"aGF&%\"gG!\"\"\"\"$F&,du**\"$#**F&)F*\"\"&F&F)F&%\"eGF
&F+**\"%;7F&)F)F,F&)F*F,F&F2F&F&*(\"&_\"\\F&)F2\"\"#F&%\"jGF&F+**\"$C#
F&)F)F1F&F2F&F*F&F+**\"%'4%F&%\"bGF&)F*\"\"%F&F;F&F&**\"%WhF&FAF&FBF&F
2F&F+*(\"&OV\"F&F9F&F6F&F&**\"%O:F&%\"fGF&F)F&FBF&F&*(\"#7F&)F*\"\")F&
F)F&F+*(\"$G&F&)F*\"\"'F&F2F&F&**FIF&FJF&)F)FCF&F*F&F&*(\"&%Q;F&%\"mGF
&F6F&F+*(F,F&)F)FNF&F*F&F+**\"%C5F&FJF&)F)F:F&F6F&F+**FenF&FJF&F5F&)F*
F:F&F+**\"$o$F&FAF&F0F&FfnF&F+*(\"$7&F&F>F&)FAF:F&F+*,\"&K%=F&FAF&FhnF
&FfnF&F2F&F+*,FEF&FAF&FhnF&FfnF&F;F&F&**F_oF&F6F&F2F&F;F&F+**F@F&F9F&F
fnF&F*F&F&*(FCF&)F*\"\"(F&FfnF&F+*,FVF&FhnF&F)F&F2F&F;F&F&*,FEF&FfnF&F
*F&F;F&F2F&F&*(\"#?F&FBF&F>F&F+*(FenF&F9F&F5F&F&**\"$g&F&FAF&F6F&FTF&F
&**\"$S#F&FAF&FBF&F5F&F+**\"%[?F&FAF&FTF&F;F&F+*(FCF&FhnF&)F)FeoF&F&*(
F\\oF&F]oF&F0F&F&*(F8F&F2F&)F;F:F&F&**\"%gDF&F)F&F]oF&FBF&F+*,F`pF&FAF
&F5F&F;F&F*F&F&*(\"#GF&FQF&F5F&F&*(\"#!)F&F2F&)F)FRF&F&*(\"#5F&F0F&FTF
&F+*(FLF&F6F&F]qF&F&**\"$+%F&FAF&FQF&F)F&F&**F=F&F>F&F*F&F;F&F&**F@F&F
fnF&F*F&FepF&F+*(\"$7\"F&FAF&FdoF&F+**\"$3#F&FfnF&FBF&F2F&F+**FbqF&Ffn
F&FBF&F;F&F&*(\"$O$F&F;F&FQF&F+*(FEF&FepF&F6F&F&*&FVF&)F2F,F&F&*&F1F&)
F*\"\"*F&F&*&FVF&)F;F,F&F+*(FenF&FepF&F5F&F&*(\"#;F&F;F&F]qF&F+**FVF&F
JF&FhnF&F2F&F+**FVF&FJF&FhnF&F;F&F&**FVF&FJF&FfnF&F2F&F+**FVF&FJF&FfnF
&F;F&F&*,\"&oF$F&FJF&F)F&F*F&F;F&F+*,F\\sF&FJF&F)F&F*F&F2F&F&*,F\\sF&F
AF&F2F&F;F&F*F&F&**FVF&FAF&F9F&F*F&F+**FVF&FAF&FepF&F*F&F+*,F\\sF&F)F&
FAF&F2F&F;F&F+**F8F&FfnF&FWF&F*F&F+**F8F&F)F&FWF&FhnF&F&**FVF&F)F&FAF&
F9F&F&**FVF&F)F&FAF&FepF&F&*(FVF&F5F&FWF&F&**FgpF&FTF&F]oF&F*F&F&**\"%
?^F&F5F&F]oF&FhnF&F+**FisF&FfnF&F]oF&F6F&F&*,F_oF&FAF&F6F&F2F&F)F&F&*,
\"&S-\"F&FAF&F6F&F;F&F)F&F+**\"#[F&FTF&FhnF&F;F&F+**\"$/(F&F5F&F6F&F;F
&F+**F\\qF&FAF&F]qF&F*F&F+**FbqF&FTF&FhnF&F2F&F+**F@F&F5F&F;F&F2F&F+*(
F\\oF&FJF&F>F&F+*(F\\oF&FJF&F0F&F+**FhqF&FAF&FhnF&F>F&F+*,FEF&FAF&F5F&
F2F&F*F&F&**\"&c%>F&FhnF&F)F&F9F&F+**\"$![F&F0F&F)F&F;F&F&**\"%sIF&Fhn
F&F)F&FepF&F+*(F_tF&FAF&FbpF&F&F&F+" }}}{EXCHG {PARA 0 "" 0 "" {TEXT 
-1 95 "Because the discriminant factors, we have two cases to consider
. Case B is the shorter factor. " }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 16 "B:=eval(A5,a=g);" }}{PARA 8 "" 1 "" {TEXT -1 43 "Erro
r, numeric exception: division by zero\n" }}}{EXCHG {PARA 0 "" 0 "" 
{TEXT -1 14 "Back to case A" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 
1101 "solve(-992*g^5*a*e+1216*a^3*g^3*e-49152*e^2*j-224*a^5*e*g+4096*b
*g^4*j-6144*b*g^4*e+14336*e^2*g^3+1536*f*a*g^4-12*g^8*a+528*g^6*e+1536
*f*a^4*g-16384*m*g^3-3*a^8*g-1024*f*a^2*g^3-1024*f*a^3*g^2-368*b*g^5*a
^2-512*a^5*b^2-18432*b*g^2*a^2*e+6144*b*g^2*a^2*j-18432*g^3*e*j+4096*e
^2*a^2*g-4*g^7*a^2+16384*g^2*a*e*j+6144*a^2*g*j*e-20*g^4*a^5+1024*e^2*
a^3+560*b*g^3*a^4-240*b*g^4*a^3-2048*b*a^4*j+4*g^2*a^7+512*b^2*g^5+491
52*e*j^2-2560*a*b^2*g^4+2048*b*a^3*j*g+28*g^6*a^3+80*e*a^6-10*g^5*a^4+
12*g^3*a^6+400*b*g^6*a+224*a^5*g*j-4096*a^2*g*j^2-112*b*g^7-208*a^2*g^
4*e+400*a^2*g^4*j-336*j*g^6+6144*j^2*g^3+16384*e^3+5*g^9-16384*j^3+102
4*j^2*a^3-16*j*a^6-16384*f*g^2*e+16384*f*g^2*j-16384*f*a^2*e+16384*f*a
^2*j-32768*f*a*g*j+32768*f*a*g*e+32768*b*e*j*g-16384*b*e^2*g-16384*b*j
^2*g-32768*a*b*e*j-49152*a^2*m*g+49152*a*m*g^2+16384*a*b*e^2+16384*a*b
*j^2+16384*a^3*m+2560*a^4*b^2*g-5120*a^3*b^2*g^2+5120*a^2*b^2*g^3+1843
2*b*g^3*e*a-10240*b*g^3*j*a-48*a^4*g^2*j-704*a^3*g^3*j-80*b*a^6*g-400*
a^4*g^2*e-4096*a^3*j*e-512*f*a^5-512*f*g^5-208*b*g^2*a^5+6144*b*a^3*e*
g-19456*g^2*a*e^2+480*g^5*a*j-3072*g^2*a*j^2+48*b*a^7,m);" }}{PARA 12 
"" 1 "" {XPPMATH 20 "6#,$*(\"&%Q;!\"\",\\u**\"$#**\"\"\")%\"gG\"\"&F*%
\"aGF*%\"eGF*F&**\"%;7F*)F.\"\"$F*)F,F3F*F/F*F**(\"&_\"\\F*)F/\"\"#F*%
\"jGF*F&**\"$C#F*)F.F-F*F/F*F,F*F&**\"%'4%F*%\"bGF*)F,\"\"%F*F9F*F***
\"%WhF*F?F*F@F*F/F*F&*(\"&OV\"F*F7F*F4F*F***\"%O:F*%\"fGF*F.F*F@F*F**(
\"#7F*)F,\"\")F*F.F*F&*(\"$G&F*)F,\"\"'F*F/F*F***FGF*FHF*)F.FAF*F,F*F*
*(F3F*)F.FLF*F,F*F&**\"%C5F*FHF*)F.F8F*F4F*F&**FVF*FHF*F2F*)F,F8F*F&**
\"$o$F*F?F*F+F*FWF*F&*(\"$7&F*F<F*)F?F8F*F&*,\"&K%=F*F?F*FYF*FWF*F/F*F
&*,FCF*F?F*FYF*FWF*F9F*F***FjnF*F4F*F/F*F9F*F&**F>F*F7F*FWF*F,F*F**(FA
F*)F,\"\"(F*FWF*F&*,F%F*FYF*F.F*F/F*F9F*F**,FCF*FWF*F,F*F9F*F/F*F**(\"
#?F*F@F*F<F*F&*(FVF*F7F*F2F*F***\"$g&F*F?F*F4F*FRF*F***\"$S#F*F?F*F@F*
F2F*F&**\"%[?F*F?F*FRF*F9F*F&*(FAF*FYF*)F.F`oF*F**(FgnF*FhnF*F+F*F**(F
6F*F/F*)F9F8F*F***\"%gDF*F.F*FhnF*F@F*F&*,F[pF*F?F*F2F*F9F*F,F*F**(\"#
GF*FOF*F2F*F**(\"#!)F*F/F*)F.FPF*F**(\"#5F*F+F*FRF*F&*(FJF*F4F*FhpF*F*
**\"$+%F*F?F*FOF*F.F*F***F;F*F<F*F,F*F9F*F***F>F*FWF*F,F*F`pF*F&*(\"$7
\"F*F?F*F_oF*F&**\"$3#F*FWF*F@F*F/F*F&**F]qF*FWF*F@F*F9F*F**(\"$O$F*F9
F*FOF*F&*(FCF*F`pF*F4F*F**&F%F*)F/F3F*F**&F-F*)F,\"\"*F*F**&F%F*)F9F3F
*F&*(FVF*F`pF*F2F*F**(\"#;F*F9F*FhpF*F&**F%F*FHF*FYF*F/F*F&**F%F*FHF*F
YF*F9F*F***F%F*FHF*FWF*F/F*F&**F%F*FHF*FWF*F9F*F**,\"&oF$F*FHF*F.F*F,F
*F9F*F&*,FgrF*FHF*F.F*F,F*F/F*F**,FgrF*F?F*F/F*F9F*F,F*F***F%F*F?F*F7F
*F,F*F&**F%F*F?F*F`pF*F,F*F&*,FgrF*F.F*F?F*F/F*F9F*F&**F%F*F.F*F?F*F7F
*F***F%F*F.F*F?F*F`pF*F***FbpF*FRF*FhnF*F,F*F***\"%?^F*F2F*FhnF*FYF*F&
**FasF*FWF*FhnF*F4F*F**,FjnF*F?F*F4F*F/F*F.F*F**,\"&S-\"F*F?F*F4F*F9F*
F.F*F&**\"#[F*FRF*FYF*F9F*F&**\"$/(F*F2F*F4F*F9F*F&**FgpF*F?F*FhpF*F,F
*F&**F]qF*FRF*FYF*F/F*F&**F>F*F2F*F9F*F/F*F&*(FgnF*FHF*F<F*F&*(FgnF*FH
F*F+F*F&**FcqF*F?F*FYF*F<F*F&*,FCF*F?F*F2F*F/F*F,F*F***\"&c%>F*FYF*F.F
*F7F*F&**\"$![F*F+F*F.F*F9F*F***\"%sIF*FYF*F.F*F`pF*F&*(FgsF*F?F*F]pF*
F*F*,**(F3F*FWF*F,F*F&*(F3F*FYF*F.F*F**$F2F*F**$F4F*F&F&F&" }}}{EXCHG 
{PARA 0 "> " 0 "" {MPLTEXT 1 0 17 "A6:=eval(A5,m=%);" }}{PARA 12 "" 1 
"" {XPPMATH 20 "6#>%#A6G,<*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F
.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF
-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0,2*&)F2F,F-F;F-F0*(\"\"&
F-)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F-F0*&\"#kF-%\"eGF-F-*&FOF-%\"jGF
-F0*(FCF-F6F-F2F-F-*(FCF-F6F-F;F-F0F-,&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F
-*&FAF0F2F,F0F-F*F-F3F-F-*(FPF-F+F-F7F-F-*&%\"fGF-)F.FHF-F-*(F;F-)F+FH
F-F.F-F-*,FCF0FDF-FUF0F+F8F.F,F-*(FRF-F<F-F3F-F-*,\"$7&F0,V**\"%C5F-FZ
F-F2F-F;F-F0**\"$#>F-F6F-FFF-FIF-F0**\"$G\"F-F6F-F2F-FMF-F-**FOF-FRF-F
IF-F2F-F-**FboF-F6F-FKF-F;F-F-**FOF-FRF-FFF-F;F-F-*(FOF-FRF-FKF-F0*(F,
F-)F2FHF-F;F-F0*(\"#KF-F6F-)F2F8F-F0*(FjoF-F6F-)F;F8F-F0*(FOF-FPF-FKF-
F0*(F`oF-FPF-FMF-F-*&F[pF-FIF-F0*(F8F-FKF-FMF-F-*&FFF-F]pF-F0*(F,F-)F;
FHF-F2F-F0*$)F2\"\"'F-F-*(FOF-FRF-FMF-F0*(F[oF-FZF-FFF-F-*(F[oF-FZF-FI
F-F-**\"$?$F-FPF-FFF-F;F-F-**\"$[%F-FPF-FIF-F2F-F0*(\"%[?F-FPF-FRF-F0*
$)F;FgpF-F-*&F^oF-)FPF,F-F-*&F^oF-)FRF,F-F-F-,(*(F,F-F;F-F2F-F0*$FIF-F
-*$FFF-F-F0F+F,F.F8F-*,\"%'4%F0,\\p**F`qF-F6F-FIF-FPF-F-**F`qF-F6F-FIF
-FRF-F0*,F\\rF-F2F-F6F-FPF-F;F-F0**FboF-FKF-F;F-FRF-F-**\"$c#F-FIF-FFF
-FPF-F-**F`qF-FPF-F2F-FRF-F0**FboF-F2F-FMF-FRF-F0**\"&S-\"F-FPF-F;F-FR
F-F-**\"$%QF-FKF-F;F-FPF-F0**FcrF-FIF-FFF-FRF-F0**FirF-F2F-FMF-FPF-F-*
,F\\rF-F2F-F6F-FRF-F;F-F-*(\"\"(F-FhoF-FIF-F-*&F[pF-FMF-F0*(\"#6F-FKF-
F]pF-F0*&FfpF-F;F-F0*(FHF-FdpF-FFF-F-*(FHF-F2F-FbqF-F-*(F\\qF-F]pF-FPF
-F0*(F`oF-F]pF-FRF-F-*(FOF-F[pF-FPF-F-*(FOF-F[pF-FRF-F-*(\"%sIF-FdqF-F
2F-F-*(\"%orF-FdqF-F;F-F0*(F^oF-FfqF-F2F-F0*(FjsF-FfqF-F;F-F0*&F4F-)F;
F^sF-F0*$)F2F^sF-F0**FjsF-FZF-FFF-F;F-F-**FjsF-FZF-F2F-FIF-F0**FboF-F6
F-FKF-FIF-F-**FboF-F6F-FFF-FMF-F-**F`oF-F6F-F2F-F]pF-F0**F`oF-F6F-F[pF
-F;F-F0*(FOF-F6F-FhoF-F-*(FOF-F6F-FdpF-F-*(F^oF-FZF-FKF-F0*(F^oF-FZF-F
MF-F-**F`qF-FFF-F6F-FPF-F-**F`qF-FFF-F6F-FRF-F0F-FgqF0F+F-F.FHF-**\"&%
Q;F0,\\u**\"$#**F-FdpF-F2F-FPF-F0**\"%;7F-FKF-FMF-FPF-F-*(\"&_\"\\F-Fd
qF-FRF-F0**\"$C#F-FhoF-FPF-F;F-F0**F\\rF-F6F-F]pF-FRF-F-**\"%WhF-F6F-F
]pF-FPF-F0*(\"&OV\"F-FdqF-FMF-F-**\"%O:F-FZF-F2F-F]pF-F-*(\"#7F-)F;FAF
-F2F-F0*(\"$G&F-FbqF-FPF-F-**F`vF-FZF-F[pF-F;F-F-*(F4F-)F2FAF-F;F-F0**
F^oF-FZF-FFF-FMF-F0**F^oF-FZF-FKF-FIF-F0**\"$o$F-F6F-FdpF-FFF-F0*(F[oF
-FhoF-)F6F,F-F0*,\"&K%=F-F6F-FIF-FFF-FPF-F0*,F\\vF-F6F-FIF-FFF-FRF-F-*
*F`wF-FMF-FPF-FRF-F0**F\\rF-FdqF-FFF-F;F-F-*(F8F-F`tF-FFF-F0*,F`uF-FIF
-F2F-FPF-FRF-F-*,F\\vF-FFF-F;F-FRF-FPF-F-*(\"#?F-F]pF-FhoF-F0*(F^oF-Fd
qF-FKF-F-**\"$g&F-F6F-FMF-F[pF-F-**\"$S#F-F6F-F]pF-FKF-F0**F`qF-F6F-F[
pF-FRF-F0*(F8F-FIF-FbtF-F-*(F[oF-F^wF-FdpF-F-*(FguF-FPF-FfqF-F-**\"%gD
F-F2F-F^wF-F]pF-F0*,F`qF-F6F-FKF-FRF-F;F-F-*(\"#GF-FbqF-FKF-F-*(\"#!)F
-FPF-FfpF-F-*(\"#5F-FdpF-F[pF-F0*(FbvF-FMF-FfpF-F-**\"$+%F-F6F-FbqF-F2
F-F-**FiuF-FhoF-F;F-FRF-F-**F\\rF-FFF-F;F-FfqF-F0*(\"$7\"F-F6F-F`tF-F0
**\"$3#F-FFF-F]pF-FPF-F0**F]yF-FFF-F]pF-FRF-F-*(\"$O$F-FRF-FbqF-F0*(F
\\vF-FfqF-FMF-F-*&F`uF-)FPF4F-F-*&FHF-)F;\"\"*F-F-*&F`uF-)FRF4F-F0*(F^
oF-FfqF-FKF-F-*(FCF-FRF-FfpF-F0**F`uF-FZF-FIF-FPF-F0**F`uF-FZF-FIF-FRF
-F-**F`uF-FZF-FFF-FPF-F0**F`uF-FZF-FFF-FRF-F-*,\"&oF$F-FZF-F2F-F;F-FRF
-F0*,FfzF-FZF-F2F-F;F-FPF-F-*,FfzF-F6F-FPF-FRF-F;F-F-**F`uF-F6F-FdqF-F
;F-F0**F`uF-F6F-FfqF-F;F-F0*,FfzF-F2F-F6F-FPF-FRF-F0**F`uF-F2F-F6F-Fdq
F-F-**F`uF-F2F-F6F-FfqF-F-**FcxF-F[pF-F^wF-F;F-F-**\"%?^F-FKF-F^wF-FIF
-F0**F`[lF-FFF-F^wF-FMF-F-*,F`wF-F6F-FMF-FPF-F2F-F-*,FgrF-F6F-FMF-FRF-
F2F-F0**\"#[F-F[pF-FIF-FRF-F0**\"$/(F-FKF-FMF-FRF-F0**FhxF-F6F-FfpF-F;
F-F0**F]yF-F[pF-FIF-FPF-F0**F\\rF-FKF-FRF-FPF-F0*(F[oF-FZF-FhoF-F0*(F[
oF-FZF-FdpF-F0**FcyF-F6F-FIF-FhoF-F0*,F\\vF-F6F-FKF-FPF-F;F-F-**\"&c%>
F-FIF-F2F-FdqF-F0**\"$![F-FdpF-F2F-FRF-F-**FjsF-FIF-F2F-FfqF-F0*(Fe[lF
-F6F-FbtF-F-F-,**(F4F-FFF-F;F-F0*(F4F-FIF-F2F-F-FJF-*$FMF-F0F0F.FgpF0
" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 26 "reevaluate  polynomial [2]" }
}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puiseux(A6,x=0,y,0);" }}
{PARA 12 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,0*&,\\u**\"$#**\"\"\")%
\"gG\"\"&F,%\"aGF,%\"eGF,!\"\"**\"%;7F,)F0\"\"$F,)F.F6F,F1F,F,*(\"&_\"
\\F,)F1\"\"#F,%\"jGF,F2**\"$C#F,)F0F/F,F1F,F.F,F2**\"%'4%F,%\"bGF,)F.
\"\"%F,F<F,F,**\"%WhF,FBF,FCF,F1F,F2*(\"&OV\"F,F:F,F7F,F,**\"%O:F,%\"f
GF,F0F,FCF,F,*(\"#7F,)F.\"\")F,F0F,F2*(\"$G&F,)F.\"\"'F,F1F,F,**FJF,FK
F,)F0FDF,F.F,F,*(F6F,)F0FOF,F.F,F2**\"%C5F,FKF,)F0F;F,F7F,F2**FYF,FKF,
F5F,)F.F;F,F2**\"$o$F,FBF,F-F,FZF,F2*(\"$7&F,F?F,)FBF;F,F2*,\"&K%=F,FB
F,FfnF,FZF,F1F,F2*,FFF,FBF,FfnF,FZF,F<F,F,**F]oF,F7F,F1F,F<F,F2**FAF,F
:F,FZF,F.F,F,*(FDF,)F.\"\"(F,FZF,F2*,\"&%Q;F,FfnF,F0F,F1F,F<F,F,*,FFF,
FZF,F.F,F<F,F1F,F,*(\"#?F,FCF,F?F,F2*(FYF,F:F,F5F,F,**\"$g&F,FBF,F7F,F
UF,F,**\"$S#F,FBF,FCF,F5F,F2**\"%[?F,FBF,FUF,F<F,F2*(FDF,FfnF,)F0FcoF,
F,*(FjnF,F[oF,F-F,F,*(F9F,F1F,)F<F;F,F,**\"%gDF,F0F,F[oF,FCF,F2*,F_pF,
FBF,F5F,F<F,F.F,F,*(\"#GF,FRF,F5F,F,*(\"#!)F,F1F,)F0FSF,F,*(\"#5F,F-F,
FUF,F2*(FMF,F7F,F\\qF,F,**\"$+%F,FBF,FRF,F0F,F,**F>F,F?F,F.F,F<F,F,**F
AF,FZF,F.F,FdpF,F2*(\"$7\"F,FBF,FboF,F2**\"$3#F,FZF,FCF,F1F,F2**FaqF,F
ZF,FCF,F<F,F,*(\"$O$F,F<F,FRF,F2*(FFF,FdpF,F7F,F,*&FeoF,)F1F6F,F,*&F/F
,)F.\"\"*F,F,*&FeoF,)F<F6F,F2*(FYF,FdpF,F5F,F,*(\"#;F,F<F,F\\qF,F2**Fe
oF,FKF,FfnF,F1F,F2**FeoF,FKF,FfnF,F<F,F,**FeoF,FKF,FZF,F1F,F2**FeoF,FK
F,FZF,F<F,F,*,\"&oF$F,FKF,F0F,F.F,F<F,F2*,F[sF,FKF,F0F,F.F,F1F,F,*,F[s
F,FBF,F1F,F<F,F.F,F,**FeoF,FBF,F:F,F.F,F2**FeoF,FBF,FdpF,F.F,F2*,F[sF,
F0F,FBF,F1F,F<F,F2**FeoF,F0F,FBF,F:F,F,**FeoF,F0F,FBF,FdpF,F,**FfpF,FU
F,F[oF,F.F,F,**\"%?^F,F5F,F[oF,FfnF,F2**FesF,FZF,F[oF,F7F,F,*,F]oF,FBF
,F7F,F1F,F0F,F,*,\"&S-\"F,FBF,F7F,F<F,F0F,F2**\"#[F,FUF,FfnF,F<F,F2**
\"$/(F,F5F,F7F,F<F,F2**F[qF,FBF,F\\qF,F.F,F2**FaqF,FUF,FfnF,F1F,F2**FA
F,F5F,F<F,F1F,F2*(FjnF,FKF,F?F,F2*(FjnF,FKF,F-F,F2**FgqF,FBF,FfnF,F?F,
F2*,FFF,FBF,F5F,F1F,F.F,F,**\"&c%>F,FfnF,F0F,F:F,F2**\"$![F,F-F,F0F,F<
F,F,**\"%sIF,FfnF,F0F,FdpF,F2*(F[tF,FBF,FapF,F,F,)%#_ZGF6F,F,*&,***F9F
,FKF,F0F,FfnF,F2*(FeoF,FKF,F5F,F2**F9F,FKF,FZF,F.F,F,*(FeoF,FKF,F7F,F,
F,)F]uF;F,F,*&,**(FeoF,FBF,F5F,F2*(FeoF,FBF,F7F,F,**F9F,FBF,FZF,F.F,F,
**F9F,FBF,F0F,FfnF,F2F,F]uF,F,*(F9F,FZF,F.F,F2*&FeoF,F7F,F2*&FeoF,F5F,
F,*(F9F,FfnF,F0F,F,*$)%\"xGF;F,,,*,\"'W@EF2,^y*&\"#=F,)F.F^qF,F2*$)F0F
^qF,F2**\"&+c#F,F:F,F5F,F.F,F2**FftF,F:F,FZF,FfnF,F,**\"&kC'F,F:F,F7F,
F0F,F,**FesF,FdpF,F5F,F.F,F2**\"&[w#F,FdpF,FZF,FfnF,F,**\"%;#*F,FdpF,F
7F,F0F,F,**\"%!3#F,FBF,FCF,FUF,F2**FJF,FBF,F-F,F5F,F,**\"$G\"F,FBF,F7F
,F?F,F,**FhnF,F1F,F7F,FUF,F,**\"%w\\F,F1F,FCF,F5F,F2**FAF,F1F,F<F,FUF,
F,**\"&s)zF,F1F,F<F,FCF,F,**FeoF,FKF,FCF,FBF,F2**F[qF,F<F,F\\qF,F.F,F2
**\"%'H\"F,F<F,F?F,FfnF,F2**FAF,FBF,F?F,F1F,F,**\"$W*F,F<F,F7F,FUF,F,*
*\"%oFF,F<F,FCF,F5F,F,**\"%g@F,F<F,F-F,FZF,F2*(FjnF,FKF,F\\qF,F,*,\"&w
X#F,FBF,F5F,F<F,FfnF,F2*,\"'[/OF,FBF,F1F,F<F,FfnF,F2*,\"&/$)*F,FZF,FBF
,F1F,F<F,F2*,\"'C-=F,FKF,FfnF,F1F,F0F,F2*,\"&?>)F,FKF,FfnF,F<F,F0F,F,*
,\"')o9\"F,FKF,FZF,F1F,F.F,F,*,FeoF,FKF,FZF,F<F,F.F,F2*,\"'7\\HF,FBF,F
:F,F.F,F0F,F2*,\"'SQ;F,FBF,FdpF,F.F,F0F,F2*(FJF,FKF,FRF,F,*(F6F,)F0F`r
F,F.F,F,*(\"#9F,FWF,FfnF,F,*(FeqF,F<F,FapF,F,*(\"#FF,FNF,FZF,F,*(\"#RF
,F_rF,F0F,F,*(FcxF,F<F,FboF,F,*(\"$K%F,FBF,FNF,F,*(FerF,FBF,FWF,F2*(\"
%o>F,F1F,FboF,F2*(F[qF,F1F,FapF,F2*(\"#KF,FapF,F7F,F2*(\"#MF,F\\qF,FCF
,F2*(\"#%*F,F?F,F-F,F,*(FMF,FUF,FRF,F,*(\"$/\"F,F5F,FboF,F2*(F_pF,F:F,
FUF,F,*(\"&o$eF,F:F,FCF,F2*(FAF,FdpF,FUF,F2*(FbwF,FdpF,FCF,F2*,\"&?2$F
,F1F,F<F,F.F,F5F,F,*,\"&#RfF,F1F,F<F,FfnF,FZF,F2*,\"&'HbF,F1F,F<F,F7F,
F0F,F2**FeoF,FUF,FKF,FBF,F2**\"&?z\"F,FZF,F[oF,FCF,F2**\"%%e\"F,F<F,FR
F,F0F,F2**\"$'*)F,FBF,FRF,FZF,F,**\"%39F,FBF,FboF,F0F,F2**\"$c#F,FBF,F
apF,F.F,F2**\"$o(F,FBF,F\\qF,FfnF,F,**\"%+?F,F1F,F-F,FZF,F,**\"%;KF,F1
F,FRF,F0F,F,**FaqF,F1F,F\\qF,F.F,F2**\"%S=F,F1F,F?F,FfnF,F,*(F9F,F]rF,
F0F,F,*(\"'gdCF,F]rF,F.F,F2*(F9F,FbrF,F0F,F,*(\"'cu9F,FbrF,F.F,F,**Fey
F,FKF,F7F,F1F,F,**F9F,FKF,F7F,F<F,F2**FeoF,FKF,F5F,F1F,F2**FeoF,FKF,F5
F,F<F,F2**\"'#*H@F,FBF,F:F,FfnF,F,**F[^lF,FBF,FdpF,FfnF,F,**FeyF,FZF,F
BF,F:F,F,**FeoF,FZF,FBF,FdpF,F,**FfpF,FUF,F[oF,FfnF,F,**FisF,F5F,F[oF,
F7F,F,**F9F,F:F,F<F,F0F,F2**\"'w*Q'F,F:F,F<F,F.F,F,**FesF,F?F,F[oF,F.F
,F2**\"&k7\"F,F[oF,F-F,F0F,F,**F9F,F1F,FdpF,F0F,F2**\"'s1aF,F1F,FdpF,F
.F,F2**FJF,FKF,FCF,FZF,F,**FAF,FKF,F-F,F0F,F2**FAF,FKF,F7F,F5F,F,**\"%
%e$F,FKF,FUF,FfnF,F2**\"&Cm#F,FBF,F-F,F1F,F,**F]oF,FBF,F-F,F<F,F2*.\"'
_(e%F,FBF,F1F,F<F,F.F,F0F,F,*,\"&c]%F,FBF,F7F,F1F,FZF,F,*,\"&K'pF,FBF,
FCF,F1F,F0F,F2*,\"&)G7F,FBF,F7F,F<F,FZF,F2*,\"&g4%F,FBF,FCF,F<F,F0F,F,
*,\"&GD#F,FBF,FUF,F1F,F.F,F2*,FeoF,FBF,F5F,F1F,FfnF,F,*,FHF,FBF,FUF,F<
F,F.F,F,**F[sF,F[oF,F7F,F1F,F2**F[sF,F[oF,F7F,F<F,F,*,FayF,F0F,F[oF,F1
F,FfnF,F,*,FayF,F0F,F[oF,F<F,FfnF,F2*,\"&Ob'F,F0F,FKF,FBF,F7F,F,*,F[al
F,F5F,FKF,FBF,F.F,F,*,FayF,FZF,F[oF,F<F,F.F,F,*,FayF,FZF,F[oF,F1F,F.F,
F2*,FayF,FZF,FKF,FBF,FfnF,F2**F[sF,F5F,F[oF,F1F,F,**F[sF,F5F,F[oF,F<F,
F2*(FJF,F\\qF,F[oF,F,*(FfpF,F[oF,FRF,F2FS,**(F6F,FZF,F.F,F2*(F6F,FfnF,
F0F,F,*$F5F,F,*$F7F,F2!\"'Fdv#F,F;*(FavF,FevF2FdalF,#\"#6F;F,**F\\]lF2
,:*&F]blF,FUF,F,*(\"#EF,F5F,F.F,F2*(F_[lF,FBF,FZF,F2*(FhoF,FfnF,FZF,F,
**\"#kF,FBF,F.F,F0F,F,*(F_[lF,F1F,F.F,F2*(FSF,F0F,F7F,F2*(F>F,F<F,F0F,
F2*(\"$g\"F,F1F,F0F,F,*(\"#'*F,F<F,F.F,F,*$FCF,F,*(F_[lF,FBF,FfnF,F2F,
,&F0F,F.F2F2FavF/F2**F_[lF2,.*(FcoF,FZF,F.F,F2*(F/F,FfnF,F0F,F,FhalF2*
&F6F,F5F,F,*&F_[lF,F1F,F,*&F_[lF,F<F,F2F,F`clF2FavFDF2**FDF2,(*(F;F,F.
F,F0F,F2*$FfnF,F,*$FZF,F,F2FdalF,FavF6F2F_vF2" }}}{EXCHG {PARA 0 "" 0 
"" {TEXT -1 15 "numerator=0 [2]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 
1 0 1630 "factor(-18*g^10-a^10-25600*e^2*a^3*g+19456*e^2*a^2*g^2+62464
*e^2*g^3*a-5120*j^2*a^3*g+27648*j^2*a^2*g^2+9216*j^2*g^3*a-2080*b*g^4*
a^4+1536*b*g^5*a^3+128*b*g^3*a^5+368*e*g^3*a^4-4976*e*g^4*a^3+4096*e*j
*a^4+79872*e*j*g^4-16384*f*g^4*b-80*j*a^6*g-1296*j*a^5*g^2+4096*b*a^5*
e+944*j*g^3*a^4+2768*j*g^4*a^3-2160*j*g^5*a^2+512*f*a^6-24576*b*a^3*j*
g^2-360448*b*e*j*g^2-98304*a^2*b*e*j-180224*f*g^2*e*a+81920*f*g^2*j*a+
114688*f*a^2*e*g-16384*f*a^2*j*g-294912*b*e^2*g*a-163840*b*j^2*g*a+153
6*f*g^6+3*a^9*g+14*a^8*g^2+112*j*a^7+27*g^8*a^2+39*g^9*a+1296*j*g^7+43
2*b*g^8-16*b*a^8-1968*e*g^7-80*e*a^7-32*a^7*g^3-34*a^6*g^4+94*a^5*g^5+
12*a^4*g^6-104*a^3*g^7+2048*e^2*a^4-58368*e^2*g^4-4096*j^2*a^4-27648*j
^2*g^4+30720*e*j*g*a^3-59392*e*j*g^2*a^2-55296*e*j*g^3*a-16384*a^4*f*b
-17920*a^2*b^2*g^4-1584*j*g^6*a+896*b*g^6*a^2-1408*b*g^7*a-256*b*a^7*g
+768*b*a^6*g^2+2000*e*g^5*a^2+3216*e*g^6*a-400*e*a^6*g+1840*e*a^5*g^2+
49152*e^3*a-245760*e^3*g+49152*j^3*a+147456*j^3*g+81920*f*g^3*e-49152*
f*g^3*j-16384*f*a^3*e-16384*f*a^3*j+212992*b*e^2*g^2+147456*b*j^2*g^2+
81920*a^2*b*e^2+16384*a^2*b*j^2+2560*a^4*b^2*g^2+10240*a^3*b^2*g^3-491
52*e^2*j*a+638976*e^2*j*g-5120*a^5*b^2*g+11264*b^2*g^5*a-49152*e*j^2*a
-540672*e*j^2*g+1536*f*g^4*a^2-4096*f*g^5*a+4096*f*g^3*a^3-3584*f*a^4*
g^2+26624*b*g^5*e-18432*b*g^5*j+458752*b*e*j*g*a+45056*b*g^3*e*a^2-696
32*b*g^4*e*a-12288*b*g^3*j*a^2+40960*b*g^4*j*a-22528*b*a^4*e*g+16384*b
*a^3*e*g^2+14336*b*a^4*j*g-32768*b^2*g^3*e+32768*b^2*g^3*j+98304*a*b^2
*e*g^2-98304*a*b^2*j*g^2+65536*a*f*b*g^3+65536*a^3*f*b*g+98304*a^2*b^2
*j*g-98304*a^2*b^2*e*g-98304*a^2*f*b*g^2+32768*a^3*b^2*e-32768*a^3*b^2
*j+1536*a^6*b^2-2560*b^2*g^6);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#*&,:
*(\"#K\"\"\"%\"eGF'%\"aGF'F'*(\"$g\"F'F(F'%\"gGF'!\"\"*(\"\"#F')F)\"\"
$F'F,F'F-*(\"\"%F')F,F/F')F)F/F'F'*(F/F'F)F')F,F1F'F'*$)F)F3F'F-*&F1F'
)F,F3F'F-*(F&F'%\"jGF'F)F'F'*(\"#'*F'F=F'F,F'F'**\"#kF'%\"bGF'F,F'F)F'
F-*(F&F'FBF'F4F'F'*(F&F'FBF'F5F'F'F',fn**\"%C5F'FBF'F=F'F,F'F'**FGF'FB
F'F(F'F,F'F-**FGF'%\"fGF'F)F'F,F'F'**F?F'FBF'F5F'F4F'F-**\"$#>F'FBF'F)
F'F7F'F'**\"$W\"F'F=F'F4F'F)F'F'**FAF'FBF'F0F'F,F'F-**\"$w\"F'F=F'F5F'
F,F'F'*(\"#!)F'F=F'F0F'F-*(\"\"&F')F)FVF'F,F'F-*(\"#[F'FBF'F9F'F'*(FTF
'FBF'F;F'F-*(\"$7\"F'F(F'F0F'F'*(\"$O$F'F(F'F7F'F'*(\"#9F'F0F'F7F'F'*(
\"\"(F'F5F'F;F'F-*(\"\"*F')F,FVF'F)F'F-*$)F)\"\"'F'F'*(\"$S#F'F=F'F7F'
F-*(\"$7&F'FJF'F5F'F-*(FfoF'FJF'F4F'F-**FOF'F(F'F5F'F,F'F-**\"$/$F'F(F
'F4F'F)F'F-*(\"%sIF'F(F'F=F'F-*&FboF')F,FboF'F'*&\"%O:F')F(F/F'F'*&F`p
F')F=F/F'F'**FGF'F)F'F=F'FBF'F-**FGF'F(F'FBF'F)F'F'F'" }}}{EXCHG 
{PARA 0 "" 0 "" {TEXT -1 49 "Case C: short factor=0; Case A: long fact
or=0 [7]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 101 "solve(32*e*a-1
60*e*g-2*a^3*g+4*g^2*a^2+2*a*g^3-a^4-3*g^4+32*j*a+96*j*g-64*b*g*a+32*b
*g^2+32*b*a^2,j);" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#,$*(\"#K!\"\",6*(
F%\"\"\"%\"eGF)%\"aGF)F)*(\"$g\"F)F*F)%\"gGF)F&*(\"\"#F))F+\"\"$F)F.F)
F&*(\"\"%F))F.F0F))F+F0F)F)*(F0F)F+F))F.F2F)F)*$)F+F4F)F&*&F2F))F.F4F)
F&*(F%F)%\"bGF)F6F)F)**\"#kF)F>F)F.F)F+F)F&*(F%F)F>F)F5F)F)F),&F+F)*&F
2F)F.F)F)F&F&" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 16 "C:=eval(A6
,j=%);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#>%\"CG,<*&),&*$)%\"xG\"\"#\"
\"\"F-%\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F
.\"\"%F-F-*(,&F2F-%\"gGF-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0
,2*&)F2F,F-F;F-F0*(\"\"&F-)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F-F0*&\"#
kF-%\"eGF-F-*(F,F-,6*(\"#KF-FPF-F2F-F-*(\"$g\"F-FPF-F;F-F0*(F,F-FKF-F;
F-F0*(F8F-FIF-FFF-F-*(F,F-F2F-FMF-F-*$)F2F8F-F0*&F4F-)F;F8F-F0*(FTF-F6
F-FFF-F-**FOF-F6F-F;F-F2F-F0*(FTF-F6F-FIF-F-F-,&F2F-*&F4F-F;F-F-F0F-*(
FCF-F6F-F2F-F-*(FCF-F6F-F;F-F0F-,&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F-*&FA
F0F2F,F0F-F*F-F3F-F-*(FPF-F+F-F7F-F-*&%\"fGF-)F.FHF-F-*(F;F-)F+FHF-F.F
-F-*,FCF0FDF-F_oF0F+F8F.F,F-*,FTF0FRF-F[oF0F+F4F.F4F0*,\"$7&F0,V**\"%C
5F-FdoF-F2F-F;F-F0**\"$#>F-F6F-FFF-FIF-F0**\"$G\"F-F6F-F2F-FMF-F-**Fbp
F-F6F-FKF-F;F-F-*(F,F-)F2FHF-F;F-F0*(FTF-F6F-FenF-F0*(FTF-F6F-FgnF-F0*
(FOF-FPF-FKF-F0*(F`pF-FPF-FMF-F-*&FenF-FIF-F0*(F8F-FKF-FMF-F-*&FFF-Fgn
F-F0*(F,F-)F;FHF-F2F-F0*$)F2\"\"'F-F-*(F[pF-FdoF-FFF-F-*(F[pF-FdoF-FIF
-F-**\"$?$F-FPF-FFF-F;F-F-**\"$[%F-FPF-FIF-F2F-F0*$)F;FaqF-F-*&F^pF-)F
PF,F-F-**F,F-FRF-F[oF0F2F4F-**F,F-FRF-F[oF0F;F4F-**FOF-FPF-FRF-F[oF0F-
*&FRF,F[o!\"#F-*,F,F-FRF-F[oF0F;F,F2F-F0*,F,F-FRF-F[oF0F2F,F;F-F0F-,(*
(F,F-F;F-F2F-F0*$FIF-F-*$FFF-F-F0F+F,F.F8F-*,\"%'4%F0,\\p**\"%[?F-F6F-
FIF-FPF-F-*,FhrF-F2F-F6F-FPF-F;F-F0**\"$c#F-FIF-FFF-FPF-F-**\"$%QF-FKF
-F;F-FPF-F0**F`sF-F2F-FMF-FPF-F-*(\"\"(F-FepF-FIF-F-*&FenF-FMF-F0*(\"#
6F-FKF-FgnF-F0*&F`qF-F;F-F0*(FHF-F^qF-FFF-F-*(FHF-F2F-FiqF-F-*(FeqF-Fg
nF-FPF-F0*(FOF-FenF-FPF-F-*(\"%sIF-F[rF-F2F-F-*(\"%orF-F[rF-F;F-F0*&F4
F-)F;FcsF-F0*$)F2FcsF-F0**F]tF-FdoF-FFF-F;F-F-**F]tF-FdoF-F2F-FIF-F0**
FbpF-F6F-FKF-FIF-F-**FbpF-F6F-FFF-FMF-F-**F`pF-F6F-F2F-FgnF-F0**F`pF-F
6F-FenF-F;F-F0*(FOF-F6F-FepF-F-*(FOF-F6F-F^qF-F-*(F^pF-FdoF-FKF-F0*(F^
pF-FdoF-FMF-F-*,F8F-F2F-F;F4FRF-F[oF0F-*,FeqF-FPF-F;F-FRF-F[oF0F0*,FAF
-F;F,F2F,FRF-F[oF0F-*.FbpF-F2F-F6F-FRF-F[oF0F;F-F0*,FOF-F2F,F6F-FRF-F[
oF0F-**F,F-F2F8FRF-F[oF0F0*(FRF,F[oF`rF2F-F0**F4F-FRF,F[oF`rF;F-F0**Fa
qF-F;F8FRF-F[oF0F0**F[sF-FFF-F6F-FPF-F-*,FOF-F6F-F;F,FRF-F[oF0F-*,F8F-
F2F4F;F-FRF-F[oF0F0*,FOF-FPF-F2F-FRF-F[oF0F-F-FcrF0F+F-F.FHF-**\"&%Q;F
0,\\u**\"$#**F-F^qF-F2F-FPF-F0**\"%;7F-FKF-FMF-FPF-F-**\"$C#F-FepF-FPF
-F;F-F0**\"%WhF-F6F-FgnF-FPF-F0*(\"&OV\"F-F[rF-FMF-F-**\"%O:F-FdoF-F2F
-FgnF-F-*(\"#7F-)F;FAF-F2F-F0*(\"$G&F-FiqF-FPF-F-*(F,F0FRF4F[o!\"$F-**
FivF-FdoF-FenF-F;F-F-*(FRF,F[oF`rF2F4F-**F,F0FRF-F[oF0F2FaqF-*(F4F-)F2
FAF-F;F-F0**F^pF-FdoF-FFF-FMF-F0**F^pF-FdoF-FKF-FIF-F0*.F^pF-FdoF-F2F-
F;F-FRF-F[oF0F-*.F^pF-F6F-FPF-FRF-F[oF0F;F-F0*,FCF-F6F-FRF,F[oF`rF;F-F
0**\"$o$F-F6F-F^qF-FFF-F0*(F[pF-FepF-)F6F,F-F0*,\"&K%=F-F6F-FIF-FFF-FP
F-F0**FhrF-F[rF-FFF-F;F-F-*(F8F-FatF-FFF-F0*(\"#?F-FgnF-FepF-F0*(F^pF-
F[rF-FKF-F-**\"$g&F-F6F-FMF-FenF-F-**\"$S#F-F6F-FgnF-FKF-F0*(F8F-FIF-F
ctF-F-*,FbpF-F6F-F;F8FRF-F[oF0F0*(F[pF-F^xF-F^qF-F-**\"%gDF-F2F-F^xF-F
gnF-F0*(\"#GF-FiqF-FKF-F-*(\"#!)F-FPF-F`qF-F-*(\"#5F-F^qF-FenF-F0*(F[w
F-FMF-F`qF-F-**\"$+%F-F6F-FiqF-F2F-F-**FivF-FPF,FRF-F[oF0F-**\"#[F-FPF
-FRF,F[oF`rF-*,\"#@F-F,F0FRF-F[oF0F;FaqF-**FaqF-FRF,F[oF`rF;F4F-*(\"$7
\"F-F6F-FatF-F0**\"$3#F-FFF-FgnF-FPF-F0*&F\\vF-)FPF4F-F-*&FHF-)F;\"\"*
F-F-*.F`pF-F6F-F;F,F2F,FRF-F[oF0F0*,\"$w&F-F;F4FPF-FRF-F[oF0F-*,FOF-F6
F-F2F8FRF-F[oF0F-*,FcsF-F2FHF;F-FRF-F[oF0F0*.F[pF-F;F,F2F-FPF-FRF-F[oF
0F0*.F`pF-F2F,F;F-FRF-F[oF0FPF-F0**F\\vF-FdoF-FIF-FPF-F0**F\\vF-FdoF-F
FF-FPF-F0*.FOF-F6F-F2F4FRF-F[oF0F;F-F0*,\"&oF$F-FdoF-F2F-F;F-FPF-F-*,F
8F-F2F,F;F-FRF,F[oF`rF0*.\"#DF-F,F0F2F,F;F8FRF-F[oF0F0*,F[pF-FdoF-F;F,
FRF-F[oF0F0*,F[pF-FdoF-F2F,FRF-F[oF0F0**F\\vF-F6F-F[rF-F;F-F0**F\\vF-F
2F-F6F-F[rF-F-**F^yF-FenF-F^xF-F;F-F-**\"%?^F-FKF-F^xF-FIF-F0**F\\\\lF
-FFF-F^xF-FMF-F-*,F`xF-F6F-FMF-FPF-F2F-F-**FbyF-F6F-F`qF-F;F-F0**FgyF-
FenF-FIF-FPF-F0*.F^pF-F2F-F6F-FPF-FRF-F[oF0F-*,FCF-F2F-F6F-FRF,F[oF`rF
-*.F4F-F,F0F2F8F;F,FRF-F[oF0F-*,\"#AF-F2F4F;F4FRF-F[oF0F-*,FbpF-F2F4FR
F-F[oF0FPF-F-*(F[pF-FdoF-FepF-F0*(F[pF-FdoF-F^qF-F0*.FeqF-F6F-F;F4FRF-
F[oF0F2F-F-*,\"#:F-F;FHF2F-FRF-F[oF0F0*,F4F-F;F,F2F-FRF,F[oF`rF0**FazF
-F6F-FIF-FepF-F0*,FevF-F6F-FKF-FPF-F;F-F-**\"&c%>F-FIF-F2F-F[rF-F0*(Fj
yF-F6F-FctF-F-F-,**(F4F-FFF-F;F-F0*(F4F-FIF-F2F-F-FJF-*$FMF-F0F0F.FaqF
0" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevaluate polynomial [2]" }
}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 10 "factor(C);" }}{PARA 12 "" 
1 "" {XPPMATH 20 "6#,$**\"#K!\"\",6*(\"#7\"\"\"%\"gGF*%\"yGF*F**()%\"a
G\"\"#F*%\"xGF*F,F*F&**\"\"$F*F1F*)F+F0F*F,F*F**(\"\")F*)F,F0F*%\"eGF*
F***\"\"%F*F/F*F7F*%\"bGF*F**(F:F*F/F*F,F*F**(F:F*F/F*)F1F0F*F**(F)F*F
>F*F+F*F**,F0F*F/F*F1F*F+F*F,F*F&**F:F*F7F*F+F*F;F*F&F*,`p*,\"\"'F*F>F
*F7F*)F/F3F*F+F*F***\"#sF*)F,F:F*%\"fGF*F4F*F&**F6F*FHF*FIF*F.F*F&**\"
#[F*F8F*)F,F3F*F+F*F&**\"#;F*F8F*FMF*F/F*F&*(F%F*FHF*)F8F0F*F***FLF*F/
F*)F1F:F*F+F*F&*.FOF*F8F*FMF*F/F*F1F*F+F*F&*.\"#'*F*F7F*F/F*F>F*F;F*F+
F*F&*,FLF*F8F*FHF*F;F*F/F*F**,FOF*F8F*F;F*FHF*F+F*F**,FLF*F8F*F1F*FMF*
F4F*F&*,FLF*F8F*F7F*F/F*F>F*F&*,\"$W\"F*F8F*F>F*F7F*F+F*F&*(F>F*F7F*)F
/F:F*F***\"\"*F*F>F*F7F*)F+F:F*F&*,F6F*F>F*F7F*F.F*F4F*F**,FDF*F>F*F7F
*F/F*)F+F3F*F&*,FDF*FMF*F1F*F;F*F^oF*F**,F0F*FMF*FEF*F1F*F;F*F**,\"#kF
*FMF*F;F*F+F*F/F*F&*,\"#QF*F7F*F1F*F.F*F+F*F&*,F%F*F7F*F.F*F>F*F;F*F&*
*FOF*FHF*)F;F0F*F4F*F&**FOF*FHF*F.F*FgoF*F***FLF*FMF*F;F*F4F*F&**FOF*F
MF*F;F*F.F*F&**FDF*F7F*F1F*FEF*F&**\"#=F*F7F*F1F*F^oF*F&**\"#aF*F,F*)F
1F3F*F^oF*F&**F0F*F,F*F`pF*FEF*F&*(FGF*F7F*F4F*F**(F6F*F.F*F7F*F***FLF
*F/F*F7F*F+F*F**,FLF*FHF*FIF*F/F*F+F*F&*.\"#5F*FMF*F/F*F1F*F;F*F4F*F&*
.F0F*FMF*F.F*F1F*F;F*F+F*F**,\"#mF*F7F*F1F*F4F*F/F*F&*,F]pF*F,F*F`pF*F
.F*F+F*F&*,F_pF*F,F*F`pF*F4F*F/F*F&*(F6F*F.F*FSF*F&*(FGF*FSF*F4F*F&F*,
&F/F**&F3F*F+F*F*!\"$F&" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 50 "C fact
ors, so it is complete [5]. Back to case A. " }}}{EXCHG {PARA 0 "> " 
0 "" {MPLTEXT 1 0 299 "solve(1024*b*j*g-1024*b*e*g+1024*f*a*g-96*b*a^2
*g^2+192*b*a*g^3+144*j*g^2*a-64*b*a^3*g+176*j*a^2*g-80*j*a^3-5*a^5*g+4
8*b*a^4-80*b*g^4+112*e*a^3+336*e*g^3+14*a^3*g^3-7*a^2*g^4-9*g^5*a+a^6-
240*j*g^3-512*f*a^2-512*f*g^2-144*e*a^2*g-304*e*g^2*a-3072*e*j+6*g^6+1
536*e^2+1536*j^2-1024*a*j*b+1024*e*b*a,f);" }}{PARA 12 "" 1 "" 
{XPPMATH 20 "6#,$*(\"$7&!\"\",V**\"%C5\"\"\"%\"bGF*%\"jGF*%\"gGF*F***F
)F*F+F*%\"eGF*F-F*F&**\"#'*F*F+F*)%\"aG\"\"#F*)F-F4F*F&**\"$#>F*F+F*F3
F*)F-\"\"$F*F***\"$W\"F*F,F*F5F*F3F*F***\"#kF*F+F*)F3F9F*F-F*F&**\"$w
\"F*F,F*F2F*F-F*F**(\"#!)F*F,F*F>F*F&*(\"\"&F*)F3FDF*F-F*F&*(\"#[F*F+F
*)F3\"\"%F*F**(FBF*F+F*)F-FIF*F&*(\"$7\"F*F/F*F>F*F**(\"$O$F*F/F*F8F*F
**(\"#9F*F>F*F8F*F**(\"\"(F*F2F*FKF*F&*(\"\"*F*)F-FDF*F3F*F&*$)F3\"\"'
F*F**(\"$S#F*F,F*F8F*F&**F;F*F/F*F2F*F-F*F&**\"$/$F*F/F*F5F*F3F*F&*(\"
%sIF*F/F*F,F*F&*&FYF*)F-FYF*F**&\"%O:F*)F/F4F*F**&F^oF*)F,F4F*F***F)F*
F3F*F,F*F+F*F&**F)F*F/F*F+F*F3F*F*F*,(*(F4F*F-F*F3F*F&*$F5F*F**$F2F*F*
F&F*" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 17 "A7:=eval(A6,f=%);" 
}}{PARA 12 "" 1 "" {XPPMATH 20 "6#>%#A7G,<*&),&*$)%\"xG\"\"#\"\"\"F-%
\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F
-F-*(,&F2F-%\"gGF-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0,2*&)F2
F,F-F;F-F0*(\"\"&F-)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F-F0*&\"#kF-%\"e
GF-F-*&FOF-%\"jGF-F0*(FCF-F6F-F2F-F-*(FCF-F6F-F;F-F0F-,&F2F-F;F0F0F-F6
F-*(F8F0F;F-F2F-F-*&FAF0F2F,F0F-F*F-F3F-F-*(FPF-F+F-F7F-F-**\"$7&F0,V*
*\"%C5F-F6F-FRF-F;F-F-**FgnF-F6F-FPF-F;F-F0**\"#'*F-F6F-FFF-FIF-F0**\"
$#>F-F6F-F2F-FMF-F-**\"$W\"F-FRF-FIF-F2F-F-**FOF-F6F-FKF-F;F-F0**\"$w
\"F-FRF-FFF-F;F-F-*(\"#!)F-FRF-FKF-F0*(FHF-)F2FHF-F;F-F0*(\"#[F-F6F-)F
2F8F-F-*(FcoF-F6F-)F;F8F-F0*(\"$7\"F-FPF-FKF-F-*(\"$O$F-FPF-FMF-F-*(\"
#9F-FKF-FMF-F-*(\"\"(F-FFF-FjoF-F0*(\"\"*F-)F;FHF-F2F-F0*$)F2\"\"'F-F-
*(\"$S#F-FRF-FMF-F0**F^oF-FPF-FFF-F;F-F0**\"$/$F-FPF-FIF-F2F-F0*(\"%sI
F-FPF-FRF-F0*&FhpF-)F;FhpF-F-*&\"%O:F-)FPF,F-F-*&FcqF-)FRF,F-F-**FgnF-
F2F-FRF-F6F-F0**FgnF-FPF-F6F-F2F-F-F-,(*(F,F-F;F-F2F-F0*$FIF-F-*$FFF-F
-F0F.FHF-*(F;F-)F+FHF-F.F-F-*,FCF0FDF-FUF0F+F8F.F,F-*(FRF-F<F-F3F-F-*,
FZF0,V**F\\oF-F6F-FFF-FIF-F0**\"$G\"F-F6F-F2F-FMF-F-**FOF-FRF-FIF-F2F-
F-**FerF-F6F-FKF-F;F-F-**FOF-FRF-FFF-F;F-F-*(FOF-FRF-FKF-F0*(F,F-FeoF-
F;F-F0*(\"#KF-F6F-FhoF-F0*(F\\sF-F6F-FjoF-F0*(FOF-FPF-FKF-F0*(F\\oF-FP
F-FMF-F-*&FhoF-FIF-F0*(F8F-FKF-FMF-F-*&FFF-FjoF-F0*(F,F-FepF-F2F-F0Ffp
F-*(FOF-FRF-FMF-F0**\"$?$F-FPF-FFF-F;F-F-**\"$[%F-FPF-FIF-F2F-F0*(\"%[
?F-FPF-FRF-F0*$FaqF-F-*&FgnF-FdqF-F-*&FgnF-FfqF-F-*,F,F-FenF-FiqF0F2F-
F;F-F0*(FenF-FiqF0F2F,F-*(FenF-FiqF0F;F,F-F-FiqF0F+F,F.F8F-*,\"%'4%F0,
\\p**FjsF-F6F-FIF-FPF-F-**FjsF-F6F-FIF-FRF-F0*,FbtF-F2F-F6F-FPF-F;F-F0
**FerF-FKF-F;F-FRF-F-**\"$c#F-FIF-FFF-FPF-F-**FjsF-FPF-F2F-FRF-F0**Fer
F-F2F-FMF-FRF-F0**\"&S-\"F-FPF-F;F-FRF-F-**\"$%QF-FKF-F;F-FPF-F0**FitF
-FIF-FFF-FRF-F0**F_uF-F2F-FMF-FPF-F-*,FbtF-F2F-F6F-FRF-F;F-F-*(FbpF-Fe
oF-FIF-F-*&FhoF-FMF-F0*(\"#6F-FKF-FjoF-F0*&FgpF-F;F-F0*(FHF-FepF-FFF-F
-*(FHF-F2F-FaqF-F-*(FfsF-FjoF-FPF-F0*(F\\oF-FjoF-FRF-F-*(FOF-FhoF-FPF-
F-*(FOF-FhoF-FRF-F-*(F_qF-FdqF-F2F-F-*(\"%orF-FdqF-F;F-F0*(FgnF-FfqF-F
2F-F0*(F_qF-FfqF-F;F-F0*&F4F-)F;FbpF-F0*$)F2FbpF-F0**FerF-F6F-FKF-FIF-
F-**FerF-F6F-FFF-FMF-F-**F\\oF-F6F-F2F-FjoF-F0**F\\oF-F6F-FhoF-F;F-F0*
(FOF-F6F-FeoF-F-*(FOF-F6F-FepF-F-*,FhpF-FenF-FiqF0F2F,F;F-F-*,FhpF-Fen
F-FiqF0F2F-F;F,F0**F,F-FenF-FiqF0F2F4F0**F,F-FenF-FiqF0F;F4F-**FjsF-FF
F-F6F-FPF-F-**FjsF-FFF-F6F-FRF-F0F-FiqF0F+F-F.FHF-**\"&%Q;F0,\\u**\"$#
**F-FepF-F2F-FPF-F0**\"%;7F-FKF-FMF-FPF-F-*(\"&_\"\\F-FdqF-FRF-F0**\"$
C#F-FeoF-FPF-F;F-F0**FbtF-F6F-FjoF-FRF-F-**\"%WhF-F6F-FjoF-FPF-F0*(\"&
OV\"F-FdqF-FMF-F-*(\"#7F-)F;FAF-F2F-F0*(\"$G&F-FaqF-FPF-F-*(F4F-)F2FAF
-F;F-F0*,F4F-FenF-FiqF0F2F8F;F-F-**\"$o$F-F6F-FepF-FFF-F0*(FZF-FeoF-)F
6F,F-F0*,\"&K%=F-F6F-FIF-FFF-FPF-F0*,F`xF-F6F-FIF-FFF-FRF-F-**F`yF-FMF
-FPF-FRF-F0**FbtF-FdqF-FFF-F;F-F-*(F8F-FdvF-FFF-F0*,FdwF-FIF-F2F-FPF-F
RF-F-*,F`xF-FFF-F;F-FRF-FPF-F-*(\"#?F-FjoF-FeoF-F0*(FgnF-FdqF-FKF-F-**
\"$g&F-F6F-FMF-FhoF-F-**FjpF-F6F-FjoF-FKF-F0**FjsF-F6F-FhoF-FRF-F0*(F8
F-FIF-FfvF-F-*(FZF-F^yF-FepF-F-*(F[xF-FPF-FfqF-F-**\"%gDF-F2F-F^yF-Fjo
F-F0*,FjsF-F6F-FKF-FRF-F;F-F-*(\"#GF-FaqF-FKF-F-*(FcoF-FPF-FgpF-F-*(\"
#5F-FepF-FhoF-F0*(FdxF-FMF-FgpF-F-**\"$+%F-F6F-FaqF-F2F-F-*.FOF-FenF-F
iqF0F2F-F;F-FRF-F0*.FOF-FenF-FiqF0F2F-F;F-FPF-F-**F]xF-FeoF-F;F-FRF-F-
**FbtF-FFF-F;F-FfqF-F0*(F\\pF-F6F-FdvF-F0**\"$3#F-FFF-FjoF-FPF-F0**F[[
lF-FFF-FjoF-FRF-F-*(F^pF-FRF-FaqF-F0*(F`xF-FfqF-FMF-F-*&FdwF-)FPF4F-F-
*&FHF-)F;FdpF-F-*&FdwF-)FRF4F-F0*(FgnF-FfqF-FKF-F-*(FCF-FRF-FgpF-F0*,F
,F-FenF-FiqF0F2F4F;F,F0*,F4F-FenF-FiqF0F2F-F;F8F-*,F,F-FenF-FiqF0F2F,F
;F4F0*,\"&oF$F-F6F-FPF-FRF-F;F-F-**FdwF-F6F-FdqF-F;F-F0**FdwF-F6F-FfqF
-F;F-F0*,Fb\\lF-F2F-F6F-FPF-FRF-F0**FdwF-F2F-F6F-FdqF-F-**FdwF-F2F-F6F
-FfqF-F-**FbzF-FhoF-F^yF-F;F-F-**\"%?^F-FKF-F^yF-FIF-F0**Fj\\lF-FFF-F^
yF-FMF-F-*(FenF-FiqF0F;FHF0*,F`yF-F6F-FMF-FPF-F2F-F-*,F]uF-F6F-FMF-FRF
-F2F-F0**FgoF-FhoF-FIF-FRF-F0**\"$/(F-FKF-FMF-FRF-F0**FcoF-F6F-FgpF-F;
F-F0**F[[lF-FhoF-FIF-FPF-F0**FbtF-FKF-FRF-FPF-F0*(FenF-FiqF0F2FHF0**Fb
[lF-F6F-FIF-FeoF-F0*,F`xF-F6F-FKF-FPF-F;F-F-**\"&c%>F-FIF-F2F-FdqF-F0*
*\"$![F-FepF-F2F-FRF-F-**F_qF-FIF-F2F-FfqF-F0*,F\\sF-FenF-FiqF0F;F,FPF
-F0*,F\\sF-FenF-FiqF0F;F,FRF-F-*,F\\sF-FenF-FiqF0F2F,FPF-F0*,F\\sF-Fen
F-FiqF0F2F,FRF-F-*(FgoF-F6F-FfvF-F-F-,**(F4F-FFF-F;F-F0*(F4F-FIF-F2F-F
-FJF-*$FMF-F0F0F.FhpF0" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevalu
ate polynomial [3]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puise
ux(A7,x=0,y,0);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#<%*$)%\"xG\"\"#\"\"
\",,F$!\"\"*&)F&\"\"$F(,&*&\"\"%F*%\"aGF(F**&F0F*%\"gGF(F(F(F(*(F&F0,.
*(\"\"(F()F1F'F(F3F(F(*(\"\"&F()F3F'F(F1F(F**$)F3F-F(F(*&F-F()F1F-F(F*
*&\"#KF(%\"eGF(F**&FAF(%\"jGF(F(F(,&*&FAF(F1F(F(*&FAF(F3F(F*F*F(*(F&F:
,:*&\"#6F()F1F0F(F**(\"#EF(F?F(F3F(F(*(FAF(%\"bGF(F8F(F(*(\"#?F(F;F(F8
F(F***\"#kF(FPF(F3F(F1F(F**(FAF(FBF(F3F(F(*(\"\"'F(F1F(F=F(F(*(\"$C#F(
FDF(F1F(F(*(\"$g\"F(FBF(F1F(F**(\"#'*F(FDF(F3F(F**$)F3F0F(F**(FAF(FPF(
F;F(F(F(,&*&\"$c#F(F1F(F(*&F]oF(F3F(F*F*F(*&)F&FWF(-%'RootOfG6#,b]l*,
\"(+W*=F(FPF()F1FWF(FBF(F3F(F(*,\"(3]6$F(FPF()F1F:F(FBF(F;F(F**,\"(%)>
_%F(FLF(FPF(FBF(FDF(F(**\"(/.*=F()FPF'F(FgoF(F;F(F(*,\")SEj6F(F;F(F1F(
)FDF'F(FBF(F(*,\"(wh]$F(F;F(F1F()FBF'F(FDF(F**,\")7\\DTF(F8F(F3F(FbpF(
FBF(F***\"'[;TF(FPF()F1F7F(FBF(F**(\"%C=F(FPF()F3\"#5F(F**,\"(GDU'F(FP
F(F?F(FepF(F3F(F(**\"'+#>)F(FPF(FinF(FbpF(F**(\"&W<$F(F_pF()F3\"\")F(F
(*,\"(wpo#F(F?F(F_pF(F;F(FBF(F(*,\"(ciP\"F(F?F(F_pF(F;F(FDF(F**(\"&oF$
F()FPF-F()F3FWF(F(*(\"'?n#*F(FepF(FgoF(F(*(\"%;?F(FBF()F3\"\"*F(F(*(\"
(wx'=F()FBF-F(F=F(F(**\"&GD#F(FPF()F3F7F(FDF(F***\"'On6F(FPF(FjrF(FBF(
F**,\"'%)fUF(F_pF(FLF(FDF(F3F(F(*,\"(k7@$F(F_pF(F8F(F=F(FBF(F**(\"&_V#
F(FPF()F1F^qF(F**,\"(3-v'F(FPF(F8F(F;F(FepF(F**,\")oBo5F(FPF(F8F(F;F(F
bpF(F***\"(SEn#F(FgoF(FBF(FDF(F***\"(S]0%F(F_pF(FLF(FinF(F(**F\\rF(Fjo
F(F_pF(FDF(F***F^sF(F_pF()F3F:F(FBF(F**(\"&7D#F(FgoF(F^rF(F(*(\")O^r5F
()FDF-F(F?F(F***\"(%ezpF(F8F(F3F(FgrF(F***\"'S=HF(FepF(FinF(F8F(F***\"
'/66F(F^rF(FBF(F?F(F***\"'_&R#F(FBF(F^tF(FLF(F(**\"''p\"=F(FinF(FBF(Fj
oF(F***\"(3'[8F(FepF(F;F(FLF(F(**\"&_b\"F(FPF(F1F(FcrF(F(**\"'[K<F(FPF
()F1FdrF(F3F(F(*,\")3q]IF(F8F(F3F(FepF(FDF(F(**\"(#>)G\"F(F_pF(F8F(F^r
F(F(*(\"&YL\"F()F1FKF(F3F(F**(\"$3(F(F8F(F]qF(F(*,\"(W83\"F(F_pF(FLF(F
BF(F3F(F**&FdrF()F3\"#7F(F(*,\"'OZ))F(F?F(F=F(FBF(FDF(F***\"'_ZrF(FPF(
FjpF(FDF(F(**\"([))*>F(FPF(FLF(FepF(F***\")WdHFF(FBF(F?F(FbpF(F(*,\"(;
C@\"F(F_pF(FinF(FDF(F1F(F**(\"&R2'F(FinF()F1FfqF(F(**\"'CEGF(F^tF(FepF
(F1F(F***\"&'4OF(FBF(FjrF(F8F(F(**\"'ce=F(FBF(F=F(FgoF(F***\"'/z]F(Fep
F(F=F(F?F(F(**\"'W\\VF(FBF(F;F(FjpF(F(**\"&%Q7F(FeqF(FBF(F1F(F***\"'SQ
;F(FjoF(F_pF(FBF(F(**\"))[Fx\"F(FctF(F3F(F8F(F(**\"';geF(FDF(F3F(F_wF(
F(**\"';OqF(FPF(FjoF(F^tF(F(**\"'s-**F(FPF(FgoF(FinF(F***\"'3)>*F(FPF(
FjpF(F=F(F(**\"'cQ:F(FPF(F?F(FjrF(F(**\"')[f$F(FPF(FLF(F^rF(F***\"';;`
F(FPF(F_wF(F;F(F***\"(KCK#F(FjoF(FepF(F3F(F***\"';%)GF(F_wF(FBF(F3F(F*
*(\"';c6F(FduF(FDF(F**(\"(?J0#F(FgoF(FbpF(F(*,\"(C#GAF(FPF(FepF(F=F(F1
F(F(*,\"(_RP&F(FPF(FbpF(F=F(F1F(F(*,\"'o>&)F(FPF(FBF(FDF(FinF(F(*.\")3
!>#=F(FPF(FBF(FDF(F;F(F8F(F(**\"'#Rr&F(F_pF(FjpF(F3F(F**,\"(sY%GF(F8F(
FinF(FBF(FDF(F(*(F\\rF(F]rF(FgoF(F(*(\"&'pHF(FbpF(F^rF(F**(\"&[o'F(FBF
(FduF(F(*(\"()oeiF(FgrF(F?F(F(*.\"(kk7)F(FPF(FBF(FDF(F=F(F1F(F**.\")'
\\ma\"F(FPF(FBF(FDF(F3F(F?F(F***\"&/$)*F(FPF(FinF(FepF(F(**\"'7\\HF(F_
pF(F^tF(FDF(F(*(F\\rF(FctF(F=F(F***\"(Oz[)F(FLF(F;F(FbpF(F(**\")'HRG#F
(FepF(F?F(FDF(F***\"')o)\\F(F8F(FinF(FbpF(F(**\"'W(f\"F(F^tF(F1F(FbpF(
F(**\"&;k\"F(FeqF(F1F(FDF(F***\"(GlK#F(FBF(F=F(FbpF(F(**\"(O:;%F(FepF(
F=F(FDF(F***\"'3m>F(FjoF(F]rF(F3F(F***\"'?:\\F(FLF(F]rF(F;F(F(**\"'g`l
F(F?F(F]rF(F=F(F***Fc\\lF(F8F(F]rF(FinF(F(**Fa\\lF(F1F(F]rF(F^tF(F***
\"'WLJF(F_pF(FjrF(F1F(F***\"(c5E\"F(F=F(FgoF(FDF(F(**\"(s)*>\"F(F;F(Fj
pF(FDF(F***\"'[osF(FinF(FjoF(FDF(F***\"(/\"fpF(FjoF(F3F(FbpF(F***\"';/
EF(F^tF(FLF(FDF(F(**\"()o5UF(F?F(F=F(FbpF(F***\"(k?R#F(FPF(FLF(FbpF(F*
*,\"(%)Rf(F(FjoF(F3F(FBF(FDF(F(*,\"'!3U*F(F^tF(F1F(FBF(FDF(F***\"&%enF
(F^rF(FBF(FDF(F(**\"&#*H&F(FDF(FjrF(F8F(F(*(\"%MEF(FcrF(F?F(F**(\"&7G
\"F(FjoF(FjrF(F**(\"&_Z(F(F_pF(F_wF(F(*(\"%tnF(FLF(FeqF(F(**\"'OR5F(F^
rF(F?F(FDF(F**,\"(#*4m)F(FjoF(FPF(FDF(F;F(F(**\"(/(GNF(FjoF(F_pF(F=F(F
**(\"&)RhF(FduF(F=F(F**(\"%3AF(FDF(FcrF(F(*(\"&[$QF(FcsF(F;F(F(*&,fo*&
\"'sA=F(F_wF(F(*(\"(;%3`F(FDF(FjoF(F***\")CaL:F(FDF(F=F(F8F(F(*&\"&?2$
F(FeqF(F(*(\"'_(e%F(FDF(F^tF(F***\"(K[U#F(FDF(FinF(F1F(F***\")g(po#F(F
DF(F;F(F?F(F***\")Ojs>F(FDF(FLF(F3F(F(*(F[zF(FPF(F^rF(F**(\"(7T6\"F(FP
F(FgoF(F**(\"()oi@F(FBF(F^tF(F(*(\"(#>!3$F(FBF(FjoF(F(*(\"'W*y*F(FjpF(
F3F(F**(\"(3A9#F(FgoF(F;F(F(*(\"(?rV#F(FjoF(F=F(F**(\"(![c:F(FLF(FinF(
F(*(\"'sIkF(F?F(F^tF(F**(FawF(F8F(F^rF(F(*(\"'o^8F(FjrF(F1F(F**(\");sx
;F(FepF(F8F(F(*(F[blF(FepF(F;F(F(*(F[blF(FbpF(F8F(F(*(F[blF(FbpF(F;F(F
(**\")+3m>F(FPF(F=F(F?F(F(**\")S-49F(FPF(FinF(F8F(F***FiyF(FPF(F^tF(F1
F(F(**\")g4S:F(FPF(F;F(FLF(F***F`qF(FPF(F3F(FjoF(F(**\"()3,QF(FBF(F=F(
F8F(F(**\"(O\">mF(FBF(FinF(F1F(F***\"(sYo'F(FBF(F;F(F?F(F(**\"(/&4\"*F
(FBF(FLF(F3F(F**,\")k)3r'F(FBF(FDF(F3F(F1F(F(**\")KWbLF(FBF(FDF(F8F(F*
**FbclF(FBF(FDF(F;F(F***FbclF(FepF(F3F(F1F(F***FbclF(FbpF(F3F(F1F(F*F(
%#_ZGF(F(*,\"(W0!>F(F_pF(F8F(F=F(FDF(F(*&,,*(F[blF(F1F(F=F(F**(F[blF(F
?F(F3F(F**(\")Ce;DF(F;F(F8F(F(*&\"(/V>%F(FinF(F(*&F`dlF(FLF(F(F()FfclF
'F(F(*,\"(O29\"F(FPF(FinF(FBF(F?F(F(*,\"(cq$=F(FPF(F^tF(FBF(F8F(F**,\"
(cAj\"F(FPF(F=F(FBF(FLF(F(*,\"'cI\")F(FPF(F^rF(FBF(F1F(F(*,\"(%y=lF(FP
F(FinF(FDF(F?F(F(*&\"%$)>F()F1FbvF(F(**\"&G&eF(FPF(F8F(FeqF(F**(\"'kO6
F(FepF(F^rF(F(*,\"(c])QF(FPF(FgoF(FDF(F3F(F**,\"(oVB#F(FPF(F^tF(FDF(F8
F(F**,\")w465F(FPF(F=F(FDF(FLF(F**,\"'+%e$F(FPF(F^rF(FDF(F1F(F(*(\"&c2
%F(F^tF(FjpF(F**(F`clF(FgrF(FDF(F**(\"*'Hj15F(FepF(FbpF(F(*(F`clF(FBF(
FctF(F**,\"(!o>&)F(FPF(F?F(FbpF(F3F(F(*(\"$E\"F()F3FKF(F1F(F**&F[blF()
FBF0F(F(*&F[blF()FDF0F(F(*,FfrF(F_pF(FinF(F1F(FBF(F(**\"(#fEHF(F_pF(F?
F(F^tF(F**,\"(%y1gF(FLF(F;F(FBF(FDF(F***FetF(F;F(F1F(FctF(F***\"(!)o9
\"F(F;F(F1F(FgrF(F*F(F(-Fbo6#,0*&,^s**FTF(F^tF(F1F(FBF(F(**\"$G\"F(F?F
(F=F(FBF(F(*(F^[lF(FepF(FDF(F***\"$#>F(FjoF(FBF(F3F(F***\"$7&F(FPF(Fin
F(FDF(F***\"%gDF(FPF(FinF(FBF(F(*(\"%[?F(FepF(F=F(F**(F-F(FeqF(F1F(F**
(F-F(F_wF(F3F(F***FenF(FPF(F^tF(F8F(F(*(F_hlF(FjoF(F_pF(F(*,\"&g`\"F(F
PF(F;F(F8F(FBF(F(*,\"%sIF(FPF(F;F(F8F(FDF(F***F[ilF(F=F(FBF(FDF(F***\"
&S-\"F(FepF(F8F(F3F(F**,\"%C5F(F;F(F1F(FBF(FDF(F(*,\"%orF(F8F(F3F(FDF(
FBF(F(*(FWF(FinF(FjoF(F**(\"%'4%F(FepF(F?F(F(**FenF(FPF(F=F(FLF(F***Fa
hlF(FPF(FLF(FBF(F(**F_hlF(FPF(FLF(FDF(F**(F_hlF(F_pF(F^tF(F**(F^[lF(FB
F(FbpF(F(**FahlF(F1F(F_pF(FinF(F(*,FchlF(FPF(F?F(FDF(F3F(F(*(FfqF(F^rF
(F?F(F(*(FTF(FBF(FgoF(F(*(FWF(F^tF(FLF(F**(FfqF(F=F(FgoF(F(**FjglF(FPF
(F^rF(F1F(F***F]hlF(FjoF(F3F(FDF(F(**F[ilF(F8F(F3F(FbpF(F**(FAF(FPF(Fj
rF(F(**F]hlF(F8F(FinF(FBF(F***FgnF(F8F(FinF(FDF(F(*(FgnF(FDF(F^rF(F**(
F[ilF(FbpF(F=F(F(*$FduF(F(*&F\\rF(FgrF(F(*$FcrF(F(*&F\\rF(FctF(F**(F[i
lF(FbpF(F?F(F(*(FgnF(FDF(FgoF(F**,F\\rF(FPF(FBF(FDF(F3F(F(**\"&%Q;F(FP
F(FepF(F3F(F***Fa[mF(FPF(FbpF(F3F(F**,F\\rF(F1F(FPF(FBF(FDF(F***Fa[mF(
F1F(FPF(FepF(F(**Fa[mF(F1F(FPF(FbpF(F(**FahlF(FLF(F_pF(F3F(F***\"%?^F(
F?F(F_pF(F;F(F(**Fh[mF(F8F(F_pF(F=F(F**,F^ilF(FPF(F=F(FBF(F1F(F**,Fchl
F(FPF(F=F(FDF(F1F(F(**FgnF(FLF(F;F(FDF(F(**\"$%QF(F?F(F=F(FDF(F***FAF(
FPF(FgoF(F3F(F***FjglF(FLF(F;F(FBF(F(**Fh[mF(F?F(FDF(FBF(F***FjglF(FPF
(F;F(FjoF(F(*,F^ilF(FPF(F?F(FBF(F3F(F***\"%#>)F(F;F(F1F(FepF(F(**F]hlF
(F^tF(F1F(FDF(F(**F[ilF(F;F(F1F(FbpF(F*F()FfclF-F(F(*&,do**F\\rF(FPF(F
;F(FBF(F(**F\\rF(FPF(F;F(FDF(F**,\"&Ob'F(F1F(FPF(FBF(F3F(F***Fe\\mF(F?
F(F3F(FDF(F(**Fh[mF(F;F(F8F(FBF(F***F^[lF(FBF(F1F(FDF(F***\"&)G7F(F1F(
F=F(FDF(F***F^[lF(FBF(F3F(FDF(F(**Fe\\mF(F?F(F3F(FBF(F***F`ilF(F;F(F8F
(FDF(F***\"&![?F(F1F(F=F(FBF(F(*,F^]mF(F1F(FPF(FDF(F3F(F(*(FenF(FjoF(F
;F(F(*(\"$[%F(FLF(F=F(F(*(\"$s'F(F?F(FinF(F**(F]hlF(FgoF(F3F(F**(FTF(F
^tF(F8F(F**(\"$![F(F1F(F^rF(F(*(\"&_2\"F(FinF(FBF(F**(\"%!o(F(FinF(FDF
(F(*(\"%%e$F(FLF(FBF(F(*(FahlF(FLF(FDF(F**(\"&_\"\\F(FepF(F1F(F(*(F[_m
F(FepF(F3F(F**(F[_mF(FbpF(F1F(F(*(F[_mF(FbpF(F3F(F**&F]hlF(FjrF(F**&FA
F(FjpF(F(**F`ilF(FPF(F?F(F;F(F***\"%;#*F(FPF(F8F(F=F(F(**\"%/()F(FPF(F
1F(FinF(F***Fh^mF(FPF(FLF(F3F(F**(\"%O:F(FPF(FjoF(F(*(FahlF(FPF(F^tF(F
(**F\\rF(F8F(FPF(FBF(F(**F\\rF(F8F(FPF(FDF(F*F(FbdlF(F(*&,**(Fa[mF(FPF
(F=F(F**(Fa[mF(FPF(F?F(F(**F[_mF(FPF(F1F(F;F(F(**F[_mF(FPF(F8F(F3F(F*F
(FfclF(F(*&Fa[mF(F?F(F**(F[_mF(F8F(F3F(F(*(F[_mF(F;F(F1F(F**&Fa[mF(F=F
(F(" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 13 "discrim=0 [4]" }}}{EXCHG 
{PARA 0 "> " 0 "" {MPLTEXT 1 0 3166 "discrim(1894400*b*a^6*e*g-3115008
*b*a^5*e*g^2+4521984*a^4*b*e*j+1890304*b^2*a^6*g^2+11632640*g^2*a*j^2*
e-3506176*g^2*a*e^2*j-41254912*a^2*g*j^2*e-411648*b*a^7*e-1824*b*g^10+
6422528*b*a^3*e^2*g-819200*b*g^4*j^2+31744*b^2*g^8+2686976*a^3*b^2*g^2
*e-1376256*a^3*b^2*g^2*j+32768*b^3*g^6+926720*e^2*a^6+2016*e*g^9+18677
76*e^3*g^3-22528*b*g^7*j-116736*b*g^7*e+425984*b^2*a^4*j*g-3211264*b^2
*a^2*g^3*e-24352*b*a^10-6750208*b*a^2*g^2*e^2-10682368*b*a^2*g^2*j^2-2
672640*a^6*e*j+4055040*b^2*a^4*g^4-32768*a^5*b^2*j-425984*b^2*g^5*e+22
512*a^6*g^6-10715136*j^3*a^3-6979584*a^2*g*e^3-291840*e^2*g^4*a^2-1111
04*g^6*e*a^3+239552*e*g^5*a^4-181696*g^4*e*a^5+1348608*e^2*g^2*a^4+155
52*b*a*g^9+173248*b*a^9*g+30507008*a^2*g*e^2*j+1288192*b^2*a^2*g^6-133
46*a^11*g+708*a^2*g^10-1081344*b^2*a^4*e*g+9*g^12-884736*a^3*g^3*e*j+7
14752*b*a^7*j-1998848*b*a^4*e^2+27295744*e*a^3*j^2-1212416*b^2*g^4*j*a
+60739*g^4*a^8-282624*g^5*e^2*a+36096*e*g^7*a^2-185856*e*g^3*a^6+50790
4*e^2*g^3*a^3+434944*e*g^2*a^7-12384*g^8*e*a+163840*a^5*b^2*e+17727488
*j^3*g*a^2+586016*j*g*a^8+703616*b*a^5*g^5-990272*b*a^6*g^4+919808*b*a
^7*g^3+153856*b*a^3*g^7-359488*b*a^4*g^6-531616*b*a^8*g^2-2322432*a^5*
e^2*g-288416*a^8*e*g-115616*a^9*j+2053120*a^6*j^2+2228224*b*e^2*g^3*a+
5373952*b*j^2*g^3*a+851968*b*e*j*g^4+18219008*b*e*j*g^2*a^2-571392*b^2
*a^7*g+2844672*a^2*g^4*e*j+32768*b^3*a^6-29696*j^2*g^6+66848*e*a^9+625
8688*e^3*a^3-8126464*b*e*j*g^3*a-15466496*b*e*j*g*a^3+98304*b*g^4*e^2+
294912*b^2*g^5*j-32768*j^3*g^3+8487936*a^4*g^2*j^2-22839296*e^2*a^3*j+
498688*a^2*g^4*j^2+159744*g^5*a*j^2-16416*g^8*a*j+2326528*e*g^3*j^2-41
61536*e^2*g^3*j-196608*a^5*b^3*g+491520*a^4*b^3*g^2-655360*a^3*b^3*g^3
+491520*a^2*b^3*g^4-196608*a*b^3*g^5-313344*b^2*g^7*a+1261056*g^3*a^6*
j-1199872*g^2*a^7*j-726848*g^4*a^5*j-6959104*a^5*g*j^2+260416*g^5*a^4*
j-4210688*a^3*g^3*j^2-2392064*b*a^4*j^2+7593984*a^5*g*e*j-942080*g^5*a
*e*j+67584*g^6*e*j+52992*j*g^7*a^2-2634*g^9*a^3-12812*a^5*g^7+74752*b^
2*a^8+6773*a^4*g^8-103936*g^6*a^3*j+8660992*a^5*b*j*g^2-3528704*a^5*b^
2*g^3-61398*a^9*g^3+2208*j*g^9+38348*a^10*g^2+(182272*a^8-5308416*j*a^
5+15335424*j*g^3*a^2+30720*g^8-458752*j*g^5-2424832*j*g^4*a-26869760*j
*g^2*a^3+19726336*j*a^4*g-851968*b*g^6-1114112*b*a^6+2162688*e*g^5+308
0192*e*a^5-978944*a^7*g+2142208*a^6*g^2-2437120*a^5*g^3+1556480*a^4*g^
4-643072*a^3*g^5+282624*a^2*g^6-135168*g^7*a+16777216*e^2*a^2+16777216
*e^2*g^2+16777216*j^2*a^2+16777216*j^2*g^2+19660800*b*g^3*a^3-14090240
*b*g^4*a^2+5373952*b*g^5*a-15400960*b*g^2*a^4+6422528*b*g*a^5+3801088*
e*g^3*a^2-6619136*e*g^4*a+6684672*e*g^2*a^3-9109504*e*a^4*g+67108864*e
*j*g*a-33554432*e*j*a^2-33554432*e*j*g^2-33554432*e^2*g*a-33554432*j^2
*g*a)*_Z+1900544*b^2*a^2*g^3*j+(-16777216*a*g^3-16777216*a^3*g+2516582
4*g^2*a^2+4194304*g^4+4194304*a^4)*_Z^2+1140736*b*g^4*e*a^3-1837056*b*
g^5*e*a^2+1632256*b*g^3*e*a^4+813056*b*g^6*e*a+6518784*b*g^4*j*a^3+198
3*a^12-58528*b*a^2*g^8+113664*e^2*g^6-3885056*b*a^6*j*g-2234368*b*g^5*
j*a^2-10110976*b*g^3*j*a^4+358400*b*g^6*j*a-40756*g^5*a^7-67108864*e^3
*j+100663296*e^2*j^2-67108864*e*j^3+8519680*b*a^3*j^2*g-126*g^11*a+167
77216*e^4+16777216*j^4+1867776*b^2*g^4*a*e-2926592*b^2*a^3*g^5-6006784
*a^4*g^2*e*j-6979584*g^2*a*j^3-1146880*g^2*a*e^3,_Z);" }}{PARA 12 "" 
1 "" {XPPMATH 20 "6#,dfl**\",W,6vl#\"\"\")%\"aG\"#7F&%\"gGF&%\"eGF&!\"
\"**\"/'*[AI9KkF&F+F&)%\"jG\"\"#F&)F*\"\"(F&F&*,\"0k7Pnnj#fF&)F*\"\"%F
&)F(\"\"&F&)%\"bGF1F&F+F&F,*,\"0?n_=%4UlF&)F*F9F&)F(F7F&F:F&F+F&F&*,\"
0sQ9WF/a$F&)F*\"\"$F&)F(\"\"'F&F:F&F+F&F&*,\"07<<P)fbJF&F6F&F8F&F:F&F0
F&F&*,\"0orK)[KrPF&F>F&F?F&F:F&F0F&F,*,\"0/vn!zC$p\"F&FBF&FDF&F:F&F0F&
F,**\"/+WLj;Q6F&)F+F1F&)F*FEF&F?F&F&**\"._rXTal\"F&F+F&F>F&)F(\"\")F&F
&**\"//2WMY^eF&FNF&F2F&)F(FCF&F,**\".k;Wn#\\;F&F+F&F/F&)F(F3F&F&**\"/g
4oglH=F&F/F&F>F&F8F&F&**\"-ksahh;F&F0F&F6F&)F(\"\"*F&F&**\"/'*)[333<\"
F&F/F&FOF&F?F&F,*(\",'HZAvNF&)F*FinF&FYF&F,**\"-c'Qk#3fF&)F*F)F&F;F&)F
(F1F&F,*,\".CEw+(RQF&F0F&FRF&)F*F1F&F+F&F,*,\"/s](eT+g$F&F0F&)F*FSF&FV
F&F;F&F,*,\"/k_2))3Z^F&F0F&F2F&FVF&F+F&F&*(\"-g`&QK]\"F&F/F&)F(\"#5F&F
,**\".!))Q\"ev\\&F&)F;FCF&F^oF&F(F&F&**\"0![;4s[a6F&FapF&FOF&F?F&F,**
\"+)[:S<'F&F'F&F0F&F*F&F,**\"-c!HS(o\\F&F]pF&F;F&F6F&F,**\",7x]n5)F&F]
pF&F+F&FBF&F&**\".cm?:F\"RF&FNF&FRF&FeoF&F,**\"/g\\i6!RZ#F&)F+FCF&FDF&
F*F&F&**\"0?2zT**[&eF&F^qF&FVF&F6F&F,**\"/cIde**>@F&FNF&FYF&FBF&F&*(\"
-?$GNF$>F&F:F&FaoF&F&**F`pF&FapF&FhnF&F*F&F&**\"0![;4s[a6F&FapF&FDF&F6
F&F,**\".#*\\K-y%\\F&F:F&F^oF&F0F&F,*,\"0+3a=>,O&F&FNF&F?F&FBF&F0F&F,*
,\"0o^&[`$pR#F&FNF&FDF&FeoF&F;F&F,*,\"0+[7e]pB\"F&FNF&F8F&FeoF&F0F&F&*
,\".k;Wn#\\;F&FNF&FDF&F*F&F0F&F,*,\"/W@i6&y$[F&FNF&FYF&F*F&F;F&F&*,\"1
;G/^E:25F&FNF&FVF&F>F&F;F&F&*,\"0?n?-o!y**F&FNF&FVF&F6F&F0F&F&*,\"0/zy
T%H\"4'F&FNF&FboF&FOF&F;F&F,*,\"0cMs[e#\\&*F&FNF&F>F&FboF&F0F&F,**\"0S
9aKx=S\"F&F^qF&F8F&FeoF&F,**\"0k3%**\\Hk\\F&F^qF&FboF&F>F&F&**\"/)o'yg
;'e%F&FNF&F6F&FDF&F,**\"0S5z[yd(QF&F^qF&FBF&F?F&F&**\"0SYi/6lA#F&F^qF&
FOF&F(F&F,**\".?$3sLY#)F&)F0FCF&F?F&FBF&F&*(\",)3\\YV?F&F]pF&FOF&F,*,
\"0))=-'=3n?F&FNF&F2F&F(F&F;F&F&*,\"/w4r$)Gc$)F&F/F&F8F&FBF&F;F&F&*,\"
0+'\\i6!RZ#F&F/F&F?F&F6F&F;F&F,*,\".cmwpqf'F&F/F&FDF&FeoF&F;F&F&*,\"/7
L`RT>8F&F/F&FYF&F*F&F;F&F,*,\"0+GL)[`)H$F&F/F&FVF&F>F&F;F&F&*,\"/g\\i6
!RZ#F&F/F&FDF&F*F&F+F&F,*,\"0SU(3AT+ZF&F/F&FVF&F6F&F+F&F,*,\"0o^&[`$pR
#F&F/F&FboF&FOF&F;F&F,*,\"/W\\F;YjMF&F/F&F8F&FeoF&F+F&F&*,\"0'4CFm,\"f
&F&F/F&FboF&F>F&F+F&F&**\".;sp!H[QF&FNF&FRF&F;F&F,**\"//$e=%>9=F&FhsF&
F8F&FeoF&F,**FXF&FhsF&FDF&F*F&F&**\".SEzfr*>F&F/F&FRF&FeoF&F&**\"/S#e/
OCx&F&FhsF&FVF&F6F&F&**\".s5L>Wr#F&F/F&FYF&FBF&F,**\"/7Db([Pn\"F&F/F&F
boF&FhoF&F&**F.F&FhsF&FOF&F(F&F&**\".w`7,_/*F&F/F&F^oF&F(F&F,**\".oBc,
\"36F&F;F&F2F&FYF&F,*(\"/w\\(pSV[\"F&FhsF&F2F&F,*(\".k;Wn#\\;F&F^qF&FY
F&F,**\"-#*p\"\\#[&*F&F0F&F>F&FRF&F,**\".SQGL<w)F&F/F&F2F&FVF&F,**\"-'
4s>8!*)F&F0F&FOF&FYF&F&*(\"+;'fL`#F&)F(\"#8F&FBF&F,**\"0/:%RJ015F&FhsF
&F>F&FboF&F,**\".C-9\"o;kF&F/F&F6F&FDF&F,**\".wdF&*pC$F&F:F&FOF&FDF&F,
**\"/+!))=!\\)G\"F&F:F&F2F&F8F&F,**\"/c%**3,GV\"F&F:F&F>F&FYF&F&**\"-#
>[)R2%)F&F;F&F>F&FhnF&F&*(\"-))Q\"ev\\&F&FapF&F]pF&F,*(\"-))Q\"ev\\&F&
FapF&)F*F^pF&F,**\"/SQwplBIF&FNF&FhoF&F;F&F,**\".S%p!z([FF&F/F&FRF&F;F
&F&*(\"/+;/'oJ7%F&F^qF&F2F&F&*,\"/%=Ln(*eB*F&F/F&F2F&F(F&F;F&F&*,\"0S9
aKx=S\"F&F/F&FBF&F?F&F+F&F&*,\"0SyqwW60$F&F/F&FOF&F(F&F+F&F,*,\"/'phGJ
qS\"F&F;F&FOF&F8F&F0F&F&*,\"/C1,I2$G$F&F;F&F>F&FDF&F0F&F,*,\"/Ob9Y?$G#
F&F;F&F6F&FYF&F0F&F&*,\"/ksU/MK\\F&F;F&F6F&FYF&F+F&F,*,\"/C!4MbBg&F&F;
F&F2F&F?F&F+F&F,*,\"/_$GEQn1#F&F;F&F2F&F?F&F0F&F&*,\"/74juL)z%F&F;F&F>
F&FDF&F+F&F&*,\"/+35DU$*oF&F;F&FhoF&FVF&F+F&F&*,\".[?Cmmu&F&F;F&FBF&FR
F&F0F&F,*,\"/?$oXY_V#F&F;F&FBF&FRF&F+F&F&*,\"-kGDx2OF&F;F&FOF&F8F&F+F&
F,**\"/w\\(pSV[\"F&F/F&FhoF&F;F&F,**\"/7$\\f\"y&G#F&FNF&F^oF&F(F&F,*,
\"0!35Tu;xjF&FNF&F8F&FBF&F;F&F&*,\"1+Gpb#[q,\"F&FNF&F?F&F6F&F;F&F,**\"
.w*e0tz^F&FaxF&F+F&F0F&F,**\"/_**=KUUSF&FNF&F8F&F>F&F&**\",gHn\\H%F&FN
F&FhnF&F*F&F,**\"-3%\\K1%RF&F+F&FOF&FYF&F,**\".wLXK&oCF&F+F&F2F&FDF&F,
**\"//rKTqKaF&FNF&FboF&FhoF&F&**\"/g\\i6!RZ#F&FeoF&FRF&FapF&F,**\"/glm
(pqf'F&FBF&FYF&FapF&F&*,\"/W$HJWTX#F&F0F&F^oF&FboF&F;F&F&*,\"/!G\"3yj(
>'F&F0F&FhoF&FboF&F+F&F,*,\"0%e26:WMYF&FNF&FOF&F(F&F0F&F&*(\"*3U`P'F&)
F(\"#9F&FeoF&F&**\".S%p!z([FF&FhnF&F:F&F+F&F,*,\"0!)3h6l$H9F&F:F&F2F&F
0F&FboF&F,*,\"/+))Q\"ev\\&F&FYF&F:F&F0F&FeoF&F&*,\"0_2\")[85A#F&F:F&F2
F&F+F&FboF&F&**\"/S=\\rNf8F&F:F&F6F&FRF&F,**\"/![#\\pDU?F&F:F&FhoF&F?F
&F&**\"-/z9tUGF&F;F&FOF&FRF&F,**\"/gLI!e>d\"F&F:F&F^oF&FVF&F,**\".?&>q
%y&pF&F:F&FBF&FhnF&F&**\"-g&=Sl3*F&F+F&F6F&FhnF&F,*&\"*cMs#zF&)F*\"#;F
&F&**\"-_vCGEsF&F0F&FDF&F2F&F&*,\".['>mkB$)F&F0F&FaxF&F;F&F(F&F,*,\"/;
s`a#H9%F&F+F&F^oF&F;F&FboF&F,**\"-39;M4$*F&F^oF&F8F&F;F&F,**\".'p8)Qw,
\"F&F^oF&F?F&F0F&F&**\".?JLrz\">F&FhoF&F8F&F0F&F,**\".?N#*=S#=F&FhoF&F
DF&F;F&F&**\".k!G**pLLF&FhoF&F8F&F+F&F&**\".#z(*3y0;F&)F*\"#6F&FboF&F+
F&F&**\"-+C)\\BY*F&F^oF&F?F&F+F&F,**\"-Siir#['F&FaoF&F(F&F+F&F,*(\"*K[
)HXF&F'F&F6F&F,*(\",!o>XM9F&)F(Fa_lF&F>F&F&*(\",[[dMe&F&F]pF&FNF&F&*(
\"+cYL:**F&FhnF&F2F&F,*(\",Ks[b,&F&FRF&FhoF&F&*(FXF&FhsF&FYF&F&*(\",))
=!\\)G\"F&F:F&F'F&F,*&\")Wt8YF&)F(F]^lF&F,*,\"0%yak/)=x%F&FVF&F:F&FOF&
F+F&F,*,\"0s')e=/9M\"F&FYF&F:F&FeoF&F+F&F,*,\"0;%))H4qCHF&FVF&F:F&FOF&
F0F&F&*,\"/CQTu@8SF&FhoF&F(F&F:F&F0F&F&*,\".'4O)[eM*F&F*F&FRF&F:F&F0F&
F,*,\"/#z8PQB*fF&FhoF&F(F&F:F&F+F&F,*.\"0cI$R\"Q_r\"F&F+F&F0F&FDF&F;F&
FeoF&F&*.\"0W,^DV8)fF&F+F&F0F&F8F&F;F&FBF&F,*.\"/;W/'=#f<F&F+F&F0F&FYF
&F;F&F*F&F,**\".k;Wn#\\;F&FNF&F0F&FYF&F,**\"/?:H4(42*F&FNF&F0F&F2F&F,*
*\".?*p6kf6F&F0F&F`_lF&F;F&F&**\".K+IOB0(F&F:F&FaxF&FboF&F&**\"._f_E&p
<F&F:F&F`_lF&F(F&F,**\".#*H&odE<F&F;F&F`_lF&F+F&F,**\".?\"HYj=?F&F:F&F
]pF&FeoF&F,**\"-Ghxd?HF&F:F&Fj_lF&F*F&F&**\",gHn\\H%F&F;F&Fj_lF&F+F&F&
*,\"/kg8eq8HF&F*F&FRF&F:F&F+F&F&*,\"/!)oEy)>\"HF&F+F&F0F&F^oF&F(F&F&**
\",c'e*4v)F&Fj_lF&FeoF&F+F&F&**\"-[sv3K;F&F0F&Fj_lF&F;F&F,**\",70G*[%*
F&F0F&F]pF&F+F&F,**\"0w(*4l%Q&Q\"F&F>F&F8F&FapF&F&*,\"/[_k5\"[I\"F&F+F
&FaxF&F;F&F(F&F&*,\".cAnCG&fF&F+F&FhnF&F;F&FeoF&F,*,\"-wL`m_XF&F+F&F]p
F&F;F&F*F&F&*.\"1gP0Wn]56F&F+F&F0F&F?F&F;F&F6F&F&*.\"0;w[D.D(yF&F+F&F0
F&FOF&F;F&FboF&F&*.\"0c1rw\\Z\"GF&F+F&F0F&F2F&F;F&F(F&F,*.\"1/Z1P3'Q@
\"F&F+F&F0F&F>F&F;F&FVF&F,*,\"/kK[`4)G%F&F+F&F0F&FhoF&F;F&F&*,\".ksMA]
+\"F&F0F&F]pF&F*F&F;F&F&*(\",O>FV<#F&)F*Fe\\lF&F;F&F,*(\",kKo_!**F&)F*
F`wF&F+F&F&*(\"+_FSjXF&F_wF&F0F&F&*(\"*70W<\"F&)F(\"#:F&F*F&F&*(\"+/\"
>fT#F&Fd\\lF&F;F&F&*(\"+!Gx@M\"F&F_wF&F+F&F&*(\",3mjDT#F&FaxF&FDF&F,*(
\",_$)=@4#F&FaoF&F?F&F,*(\",;w'>#4\"F&F^elF&FVF&F,*(\",G8&[R9F&F[elF&F
boF&F&*(\"+GH\"oe&F&)F*FdelF&F(F&F,*(\",3e\")H_'F&F^elF&F0F&F,*(\".gp0
Y5!QF&FaxF&FNF&F&*(\".!)[vh%R<F&FaxF&F/F&F&**\"-))Q\"ev\\&F&FhnF&F:F&F
0F&F&**\".W0eDo9(F&F:F&F^oF&F+F&F&*,\"/smbuf7hF&F+F&F>F&F8F&F0F&F,*,\"
/+'*op\"zL%F&F+F&F6F&FDF&F0F&F&*,\".SY#)RF!zF&F+F&FBF&FYF&F0F&F,*,\"/!
[g%*)p^9F&F+F&FOF&F?F&F0F&F&*,\".![sv3K;F&F+F&F0F&FhnF&F*F&F&*,\".wxi6
&*4\"F&F+F&F0F&FRF&F;F&F,**\",wP!)pd#F&F/F&FhnF&F*F&F&**\"-)o-W_g\"F&F
0F&F]pF&FBF&F&*,\".sux!=67F&F0F&FhnF&FeoF&F;F&F,**\"/g\\i6!RZ#F&FhoF&F
boF&FapF&F,**F[\\lF&F2F&FVF&FapF&F&**\",_.Qh\\'F&Fj_lF&F0F&FeoF&F,**\"
-g4Snr<F&F^elF&F;F&F(F&F&**\"-g@lE')RF&FaoF&F0F&F(F&F&**\"-7(RF[`*F&F`
_lF&F;F&FVF&F&**\"-[criX()F&F`_lF&F0F&FboF&F,**\"-+#R\"\\M_F&FaxF&F0F&
FVF&F&**\"-'*)GhMn%F&FaxF&F;F&F?F&F,**\".#zpJcr9F&FaxF&F+F&FVF&F,**\",
CQ<GY$F&F'F&F;F&FeoF&F&**\",?fM**e)F&Fj_lF&F;F&FBF&F&**\",35h`#=F&F_wF
&F;F&F*F&F,*(\",?>wZ-&F&F`_lF&F8F&F&" }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 10 "factor(%);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#,$**\"(
/V>%\"\"\"),&%\"aGF&%\"gG!\"\"\"\"&F&,2*(\"#<F&)F)\"\"#F&F*F&F+*(\"#:F
&)F*F1F&F)F&F+*&\"#6F&)F)\"\"$F&F&*&\"#@F&)F*F8F&F&*&\"$%QF&%\"eGF&F&*
(\"$G\"F&%\"bGF&F)F&F&*&F=F&%\"jGF&F+*(F@F&FAF&F*F&F+F&),:*(\"#KF&F>F&
F)F&F&*(\"$g\"F&F>F&F*F&F+*(F1F&F7F&F*F&F+*(\"\"%F&F4F&F0F&F&*(F1F&F)F
&F;F&F&*$)F)FMF&F+*&F8F&)F*FMF&F+*(FHF&FCF&F)F&F&*(\"#'*F&FCF&F*F&F&**
\"#kF&FAF&F*F&F)F&F+*(FHF&FAF&F4F&F&*(FHF&FAF&F0F&F&F1F&F+" }}}{EXCHG 
{PARA 0 "" 0 "" {TEXT -1 142 "Note that factor (a-g) has already been \+
considered. The next shortest factor is considered in case D. The long
est is considered in case A. [7]" }}}{EXCHG {PARA 0 "> " 0 "" 
{MPLTEXT 1 0 70 "solve(-17*a^2*g-15*g^2*a+11*a^3+21*g^3+384*e+128*b*a-
384*j-128*b*g,j);" }}{PARA 11 "" 1 "" {XPPMATH 20 "6#,0**\"#<\"\"\"\"$
%Q!\"\"%\"aG\"\"#%\"gGF&F(**\"\"&F&\"$G\"F(F+F*F)F&F(*(\"#6F&F'F(F)\"
\"$F&*(\"\"(F&F.F(F+F1F&%\"eGF&*(F1F(%\"bGF&F)F&F&*(F1F(F6F&F+F&F(" }}
}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 17 "D1:=eval(A7,j=%);" }}{PARA 
12 "" 1 "" {XPPMATH 20 "6#>%#D1G,<*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F
-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2
F-%\"gGF-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0,.*&#\"#6\"\"'F-
*&)F2F,F-F;F-F-F-*&#\"#:F,F-*&)F;F,F-F2F-F-F-*&#\"#<FHF-*$)F2F4F-F-F0*
&#\"#8F,F-*$)F;F4F-F-F0*&#FCF4F-*&F6F-F2F-F-F0*&#FCF4F-*&F6F-F;F-F-F-F
-,&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F-*&FAF0F2F,F0F-F*F-F3F-F-*(%\"eGF-F+
F-F7F-F-**\"$7&F0,V**\"%C5F-F6F-F^oF-F;F-F0**\"#'*F-F6F-FJF-FOF-F0**\"
$#>F-F6F-F2F-FYF-F-**\"#kF-F6F-FTF-F;F-F0*(\"\"&F-)F2F[pF-F;F-F0*(\"#[
F-F6F-)F2F8F-F-*(\"#!)F-F6F-)F;F8F-F0*(\"$7\"F-F^oF-FTF-F-*(\"$O$F-F^o
F-FYF-F-*(\"#9F-FTF-FYF-F-*(\"\"(F-FJF-FbpF-F0*(\"\"*F-)F;F[pF-F2F-F0*
$)F2FHF-F-**\"$W\"F-F^oF-FJF-F;F-F0**\"$/$F-F^oF-FOF-F2F-F0*&FHF-)F;FH
F-F-*&\"%O:F-)F^oF,F-F-*(\"%sIF-F^oF-,0**FRF-\"$%QF0F2F,F;F-F0**F[pF-
\"$G\"F0F;F,F2F-F0*(FGF-F]rF0F2F4F-*(FjpF-F_rF0F;F4F-F^oF-*(F4F0F6F-F2
F-F-*(F4F0F6F-F;F-F0F-F0**FcoF-F6F-F[rF-F;F-F-*&FgqF-)F[rF,F-F-*(\"$S#
F-F[rF-FYF-F0**\"$w\"F-F[rF-FJF-F;F-F-**FcoF-F2F-F[rF-F6F-F0**FcoF-F^o
F-F6F-F2F-F-**FaqF-F[rF-FOF-F2F-F-*(FapF-F[rF-FTF-F0F-,(*(F,F-F;F-F2F-
F0*$FOF-F-*$FJF-F-F0F.F[pF-*(F;F-)F+F[pF-F.F-F-*,FCF0FDF-FjnF0F+F8F.F,
F-*(F[rF-F<F-F3F-F-*,F`oF0,V**FgoF-F6F-FJF-FOF-F0**F_rF-F6F-F2F-FYF-F-
**F_rF-F6F-FTF-F;F-F-*(F,F-F\\pF-F;F-F0*(\"#KF-F6F-F_pF-F0*(F^tF-F6F-F
bpF-F0*(FioF-F^oF-FTF-F0*(FgoF-F^oF-FYF-F-*&F_pF-FOF-F0*(F8F-FTF-FYF-F
-*&FJF-FbpF-F0*(F,F-F]qF-F2F-F0F^qF-**\"$?$F-F^oF-FJF-F;F-F-**\"$[%F-F
^oF-FOF-F2F-F0*$FeqF-F-*&FcoF-FhqF-F-*(\"%[?F-F^oF-F[rF-F0*(FaoF-F_sF0
F;F,F-*&FcoF-FfrF-F-*(FioF-F[rF-FYF-F0**FioF-F[rF-FJF-F;F-F-*,F,F-FaoF
-F_sF0F2F-F;F-F0**FioF-F[rF-FOF-F2F-F-*(FaoF-F_sF0F2F,F-*(FioF-F[rF-FT
F-F0F-F_sF0F+F,F.F8F-*,\"%'4%F0,\\p**F]uF-F6F-FOF-F^oF-F-*,FguF-F2F-F6
F-F^oF-F;F-F0**\"$c#F-FOF-FJF-F^oF-F-**F]rF-FTF-F;F-F^oF-F0**F]rF-F2F-
FYF-F^oF-F-*(FjpF-F\\pF-FOF-F-*&F_pF-FYF-F0*(FGF-FTF-FbpF-F0*&F_qF-F;F
-F0*(F[pF-F]qF-FJF-F-*(F[pF-F2F-FeqF-F-*(FgtF-FbpF-F^oF-F0*(FioF-F_pF-
F^oF-F-*(FjqF-FhqF-F2F-F-*(\"%orF-FhqF-F;F-F0*&F4F-)F;FjpF-F0*$)F2FjpF
-F0**F_rF-F6F-FTF-FOF-F-**F_rF-F6F-FJF-FYF-F-**FgoF-F6F-F2F-FbpF-F0**F
goF-F6F-F_pF-F;F-F0*(FioF-F6F-F\\pF-F-*(FioF-F6F-F]qF-F-*(FgoF-FbpF-F[
rF-F-*(FioF-F_pF-F[rF-F-*(FcoF-FfrF-F2F-F0**F,F-FaoF-F_sF0F;F4F-**F\\v
F-FOF-FJF-F[rF-F0**F_rF-FTF-F;F-F[rF-F-**F]uF-F6F-FOF-F[rF-F0**F]uF-FJ
F-F6F-F[rF-F0**F]uF-F^oF-F2F-F[rF-F0*(FjqF-FfrF-F;F-F0**F_rF-F2F-FYF-F
[rF-F0**F]uF-FJF-F6F-F^oF-F-*,FguF-F2F-F6F-F[rF-F;F-F-*,FHF-FaoF-F_sF0
F2F,F;F-F-*,FHF-FaoF-F_sF0F2F-F;F,F0**\"&S-\"F-F^oF-F;F-F[rF-F-**F,F-F
aoF-F_sF0F2F4F0F-F_sF0F+F-F.F[pF-**\"&%Q;F0,\\u**\"$#**F-F]qF-F2F-F^oF
-F0**\"%;7F-FTF-FYF-F^oF-F-**\"$C#F-F\\pF-F^oF-F;F-F0**\"%WhF-F6F-FbpF
-F^oF-F0*(\"&OV\"F-FhqF-FYF-F-*(\"#7F-)F;FAF-F2F-F0*(\"$G&F-FeqF-F^oF-
F-*(F4F-)F2FAF-F;F-F0**\"$o$F-F6F-F]qF-FJF-F0*(F`oF-F\\pF-)F6F,F-F0*,
\"&K%=F-F6F-FOF-FJF-F^oF-F0**FguF-FhqF-FJF-F;F-F-*(F8F-F[wF-FJF-F0*(\"
#?F-FbpF-F\\pF-F0*(FcoF-FhqF-FTF-F-**\"$g&F-F6F-FYF-F_pF-F-**FhrF-F6F-
FbpF-FTF-F0*(F8F-FOF-F]wF-F-*(F`oF-F]zF-F]qF-F-*.FioF-FaoF-F_sF0F2F-F;
F-F[rF-F0*,F,F-FaoF-F_sF0F2F4F;F,F0**F_zF-FYF-F^oF-F[rF-F0**\"$![F-F]q
F-F2F-F[rF-F-**\"$/(F-FTF-FYF-F[rF-F0**FjqF-FOF-F2F-FfrF-F0**F^pF-F_pF
-FOF-F[rF-F0*(FaoF-F_sF0F;F[pF0**FguF-FJF-F;F-FfrF-F0**FgxF-F2F-F6F-Ff
rF-F-**\"%gDF-F2F-F]zF-FbpF-F0*(\"#GF-FeqF-FTF-F-**FguF-F6F-FbpF-F[rF-
F-*(FapF-F^oF-F_qF-F-*(\"#5F-F]qF-F_pF-F0*(FdyF-FYF-F_qF-F-**\"$+%F-F6
F-FeqF-F2F-F-*(FdpF-F6F-F[wF-F0*.FioF-FaoF-F_sF0F2F-F;F-F^oF-F-*(FfpF-
F[rF-FeqF-F0*(FcoF-FfrF-FTF-F-*(FCF-F[rF-F_qF-F0*(F`yF-FfrF-FYF-F-*(\"
&_\"\\F-F^oF-FfrF-F-*(Fh\\lF-FhqF-F[rF-F0**\"$3#F-FJF-FbpF-F^oF-F0*&Fg
xF-)F^oF4F-F-*&F[pF-)F;F\\qF-F-**F`\\lF-FJF-FbpF-F[rF-F-*(FaoF-F_sF0F2
F[pF0**FguF-FTF-F[rF-F^oF-F0**FgxF-F6F-FhqF-F;F-F0**FgxF-F2F-F6F-FhqF-
F-**Fg[lF-F_pF-F]zF-F;F-F-**\"%?^F-FTF-F]zF-FOF-F0**Fg]lF-FJF-F]zF-FYF
-F-*&FgxF-)F[rF4F-F0*,F_zF-F6F-FYF-F^oF-F2F-F-**FapF-F6F-F_qF-F;F-F0**
F`\\lF-F_pF-FOF-F^oF-F0*,F4F-FaoF-F_sF0F2F8F;F-F-*,F`yF-F6F-FOF-FJF-F[
rF-F-*,FgxF-FOF-F2F-F^oF-F[rF-F-*,F`yF-FJF-F;F-F[rF-F^oF-F-*,F]uF-F6F-
FTF-F[rF-F;F-F-*,F4F-FaoF-F_sF0F2F-F;F8F-*,F,F-FaoF-F_sF0F2F,F;F4F0*,
\"&oF$F-F6F-F^oF-F[rF-F;F-F-*,Ff^lF-F2F-F6F-F^oF-F[rF-F0*,FdxF-F6F-FYF
-F[rF-F2F-F0*,F^tF-FaoF-F_sF0F;F,F^oF-F0*,F^tF-FaoF-F_sF0F;F,F[rF-F-*,
F^tF-FaoF-F_sF0F2F,F^oF-F0*,F^tF-FaoF-F_sF0F2F,F[rF-F-**F^yF-F\\pF-F;F
-F[rF-F-**F]uF-F6F-F_pF-F[rF-F0**FgxF-F6F-FfrF-F;F-F0**F[]lF-F6F-FOF-F
\\pF-F0*,F`yF-F6F-FTF-F^oF-F;F-F-**\"&c%>F-FOF-F2F-FhqF-F0*(F^pF-F6F-F
]wF-F-F-,**(F4F-FJF-F;F-F0*(F4F-FOF-F2F-F-FSF-FXF0F0F.FHF0" }}}{EXCHG 
{PARA 0 "" 0 "" {TEXT -1 25 "reevaluate polynomial [3]" }}}{EXCHG 
{PARA 0 "> " 0 "" {MPLTEXT 1 0 11 "factor(D1);" }}{PARA 12 "" 1 "" 
{XPPMATH 20 "6#,`u*$)%\"xG\"\"'\"\"\"F(*0\"\"$F(\"#k!\"\"%\"aGF(F&F(%
\"yG\"\"&%\"bGF(%\"gG\"\"#F(*(F-F(F&F()F.F*F(F(*(%\"eGF(F&F()F.\"\"%F(
F(*(F1F()F&F/F(F.F(F(*&F0F(F7F(F(*$F4F(F,*&)F&F8F(F.F(F(*&)F&F2F()F.F2
F(F,*,\"#FF(\"&%Q;F,F&F(F.F/F1F/F,*,\"\"*F(\"%[?F,F.F'F6F(F1F*F,*,FCF(
FDF,F.F'F0F(F1F8F(*,\"#8F(\"#KF,F&F8F.F2F1F2F(*.\"#<F(\"$%QF,F.F*F&F*F
-F2F1F(F,*.F/F(\"$G\"F,F.F*F&F*F1F2F-F(F,*,\"#6F(FNF,F.F*F&F*F-F*F(*,
\"\"(F(FPF,F.F*F&F*F1F*F(**FCF(\"(w&[5F,F.F'F1F'F(*(FCF,F.F'F0F*F(*(\"
\")F,F.F'F6F2F(*()F&F*F(FAF(F1F(F(*,F*F,F&F(F.F/F0F(F6F(F,*(FDF,F-F8F.
F/F,*.FTF(\"&_\"\\F,F-F8F&F(F.F/F1F(F(*,FGF,F-F*F&F(F.F/F1F2F(*.F/F(\"
$w&F,F-F*F&F(F.F/F0F(F,*.F*F(\"%'4%F,F-F*F.F'F0F(F1F(F,*.FTF(\"&)G7F,F
-F*F&F2F.F8F1F(F,*,FYF,F-F(F.F/F0F(F1F(F(*.F*F(\"#;F,F-F(F&F2F.F*F1F(F
(*.F*F(FcoF,F-F(F&F2F.F8F6F(F,*.\"#@F(F^oF,F-F(F&F2F.F8F1F*F,*,F*F,F-F
(F&F*F.F*F0F(F(*,\"#CF,F-F(F.F'F0F2F1F(F,*.F+F,F-F(F&F(F.F/F6F(F1F(F,*
,F*F(FcoF,F.F/F6F(F1F(F(*,FFF(FKF,F&F2F.F*F1F2F(*,F2F(F*F,F&F2F.F*F0F(
F(*0FRF(\"#[F,F-F(F&F2F.F8F0F(F1F(F(*.F*F(\"%#>)F,F-F2F&F(F.F/F1F*F(*.
F*F(FGF,F-F2F.F'F6F(F1F(F,*.\"#:F(FapF,F-F2F.F'F0F(F1F2F,*.FTF(\"$)GF,
F-F2F&F2F.F8F0F(F,*.F/F(FNF,F-F2F&F(F.F/F6F(F,*.FfoF(FapF,F-F2F&F2F.F8
F1F2F,*.FFF(FapF,F-F(F&F(F.F/F1F8F,*,FFF,F-F(F&F(F.F/F0F2F,*.FTF(F_pF,
F-F(F.F'F0F(F6F(F(*.F*F(F^oF,F-F(F.F'F0F(F1F*F,*.FFF(FGF,F-F(F.F'F6F(F
1F2F,*,FcoF,F-F(F&F8F.F2F1F(F,*,FTF(\"'cu9F,F-F8F&F2F.F8F,*,F/F(\"'W@E
F,F-F*F.F'F1F*F(**\"%WhF,F-F*F.F'F6F(F,*,FMF(\"#'*F,F-F2F&F8F.F2F,*,F*
F(F^oF,F-F*F.F/F1F(F,*.FfqF,F-F2F&F(F.F/F0F(F1F(F,**FioF,F-F2F.F'F0F2F
(**FioF,F-F2F.F/F0F(F(*,FCF(FapF,F-F2F.F/F1F2F,*,\"#XF(FVF,F-F2F.F'F1F
8F(*(F-F(FenF(FAF(F(*,FCF(\"')GC&F,F-F(F.F'F1F/F(**FcoF,F-F(F.F/F6F(F(
*,FCF(F^oF,F-F(F.F/F1F*F,**\"&GP(F,F-F/F&F(F.F/F(**\"(kGd\"F,F-F/F.F'F
1F(F(*,\"#HF(FfqF,F-F2F&F2F.F*F,*(\")_:JGF,F.F'F-F'F(**F*F,F&F8F.F2F0F
(F,*(FenF(F4F(F6F(F(*,\"#jF(FDF,F&F2F.F8F1F8F,**FFF,F&F2F.F8F0F2F,*.FF
F(FPF,F&F(F.F/F6F(F1F2F(*.F*F(FKF,F&F2F.F8F0F(F1F2F,*.FTF(FcoF,F&F2F.F
8F6F(F1F(F(*,FcoF,F.F'F0F(F6F(F1F(F,*,F*F,F&F*F.F*F0F(F1F(F,*,FJF(F`qF
,F-F8F.F'F0F(F,*,F/F(FVF,F-F8F.F'F1F2F(**\"#\")F(FDF,F.F/F1F8F,*(F*F,F
.F/F0F2F," }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 20 "puiseux(D1,x=0
,y,0);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#<%-%'RootOfG6#,*\")_:JG!\"\"
*&,N*(\"';W7\"\"\"%\"eGF.)%\"gG\"\"$F.F)*(\"&cm%F.%\"bGF.)F1\"\"%F.F.*
&\"$H(F.)F1\"\"'F.F.*&\"(w&[5F.)F5F2F.F.*&\"(W*QNF.)F/\"\"#F.F.**\"&O2
#F.F5F.)%\"aGF2F.F1F.F)**\"(['z6F.FFF.)F5FBF.F1F.F)**\"&s9%F.F/F.)FFFB
F.F1F.F)**\"&S=&F.F5F.FLF.)F1FBF.F)**\"(o(GTF.F/F.F5F.FFF.F.**FDF.F5F.
FFF.F0F.F)**F-F.F/F.FOF.FFF.F)*(\"$S&F.FEF.F0F.F.*(\"%3YF.F/F.FEF.F)*(
FHF.FLF.FIF.F.*(\"%:7F.FLF.F6F.F.*(\"%e9F.)F1\"\"&F.FFF.F.*(\"#=F.)FFF
hnF.F1F.F.*$)FFF;F.F.**\"(s%p<F.F5F.F/F.F1F.F)*(\"%'\\#F.F5F.)FFF7F.F)
*(\"$N\"F.FboF.FOF.F.F.)%#_ZGF2F.F.*&,6*(\"'Cm=F.FFF.F0F.F)*&\"(%=P%*F
.FIF.F)*&\"'o*R\"F.F6F.F)**F@F.F5F.F1F.FFF.F.*(F_oF.F/F.FFF.F.*&\"%G<F
.FboF.F)*(\"&7L*F.FOF.FLF.F)*(FDF.FEF.F1F.F)*(FHF.F5F.FLF.F.*(\"(;%3`F
.F/F.F1F.F.F.)FfoFBF.F.*(F(F.F5F.FfoF.F.*$)%\"xGFBF.,.*(\"go;cH<N&GOqc
tF*[#)=d!)p1]N\\Yio;ZGXwC4%\\`2K?#F),\\p**\"(K#fLF.FgnF.FFF.F/F.F.**\"
(gTC\"F.FEF.F0F.F/F.F.**FKF.F[oF.F/F.F1F.F.*(\")WdxZF.FAF.F0F.F)*(\"&
\\!fF.)F1\"\")F.FFF.F)*(\"(;'z;F.F:F.F/F.F.*(\"#FF.)FFF\\rF.F1F.F)**\"
()[RAF.F5F.FgnF.FLF.F.*(\"'KkyF.F[oF.FIF.F)*,\")#*4qjF.F5F.FOF.FLF.F/F
.F)**\")[_#f\"F.FAF.FLF.F1F.F)*(\"&K(yF.)F1\"\"(F.FLF.F)*(\"&1-\"F.F6F
.F[oF.F)*(\"*Gx@M\"F.F>F.FEF.F.*(F_oF.FAF.FEF.F)**\"'S%H)F.F5F.F0F.Fbo
F.F.**\"(Si'=F.F5F.F6F.FEF.F.**\"('HfBF.F5F.FboF.F/F.F)*(\"$C$F.FOF.)F
FF]sF.F)*(\"&O7'F.F:F.FEF.F)*(\"%/BF.F/F.F]oF.F.*(\"&=1$F.FgnF.FboF.F)
*(\"%oAF.F0F.F]oF.F)**\"(W(>6F.F5F.F:F.FFF.F.**\"(g$*z#F.FLF.F6F.F/F.F
.*$)FF\"\"*F.F)*&\"*K[)HXF.)F/F2F.F.*&\"&$o>F.)F1FjtF.F)**\"*k'pf!*F.F
FF.F5F.FAF.F.**\"())y2(F.FboF.FIF.F1F.F)**\")kOB@F.FEF.FIF.FOF.F)**Ffu
F.FLF.FIF.F0F.F)*,FgrF.F5F.F0F.F/F.FFF.F)**\"&[w#F.F5F.F]oF.F1F.F.**\"
'S5JF.FboF.FOF.F/F.F.**\"*w(zRgF.F/F.FLF.FIF.F.**\"'gt?F.F5F.FOF.F[oF.
F.*,FfuF.F5F.FEF.F/F.F1F.F)**FhqF.FOF.FFF.FAF.F)*(\"%O:F.F5F.F[tF.F.F]
s*&F]qF.,\\p*,\"$V#F.\"(/V>%F)F1FhnFFF.F/F.F.*,\"#XF.\"(_r4#F)FFF2F1F2
F/F.F.*,F2F.FivF)FFFhnF/F.F1F.F.**F`rF.\"&oF$F)F/FBF1F2F)**\"%(=#F.\"+
[O[Z@F)F1F\\rFFF.F)**FhvF.\"(3')Q)F)F1F;F/F.F.*(FbwF)FFF\\rF1F.F)*,\"#
\")F.F\\wF)F5F.F1FhnFFFBF.*(\"&GP(F)FFFhnF5FBF)*.FjtF.\"%#>)F)F5F.F1FB
FFFBF/F.F)*,FjtF.F_wF)F/FBFFFBF1F.F)**F9F.\"*74(o`F)F1F]sFFFBF)**\"$*=
F.\"+C=ut5F)F1F7FFFhnF)*(\"$K%F)F5F2FFF2F.*(F_wF)F/FBFFF2F)*,\"#:F.F=F
)F5F.F1F2FFF7F.*,FdoF.FivF)F5F.F1F7FFF2F.**\"&wX#F)F5F.FFF7F/F.F)**F2F
.F^xF)F1FBFFF]sF)**\"$n&F.F^xF)F1F;FFF2F)*(\")Ce;DF)F/F.FFF;F.**F\\yF.
FaxF)F1FhnFFF7F)**\"#@F.F^xF)F1F2FFF;F)*,FgwF.FivF)F5F.F1F;FFF.F.*,\"$
0%F.FdwF)FFFBF1F7F/F.F.*&\",'\\e?)z&F)FFFjtF)*&\"$G\"F)F/F2F.*(F9F.Fbw
F)F1FjtF)**\"#kF)FFF.F5F.F/FBF.**F[xF)FFF7F5FBF1F.F)*,F2F.F[xF)FFF2F5F
BF1FBF)*,F2F.F[xF)FFFBF5FBF1F2F)*.FjtF.F[xF)F5F.F1F2F/F.FFF.F)**F\\wF)
F5F.FFF;F1F.F.*,F[wF.FdwF)FFF7F1FBF/F.F.**\"#'*F)F/F.FFFBF5FBF.*,FfxF.
FivF)F5F.F1FBFFFhnF.*.F2F.F[xF)F5F.FFF2F/F.F1F.F)*,F`rF.F_wF)F1FBFFF.F
/FBF)*(\")O([x$F)F5F.FFF]sF.F)#\"#8FBF.*,\"aowdjq**RV./Ut([l!)*yEL([3X
C0/x'*[p&41l/.cF)FaqF;,8*&F_wF.FIF.F)**\"&gP&F.F5F.F1F.FFF.F)*(\"&c]%F
.F5F.FLF.F.*(\"&SI#F.F5F.FOF.F.*(\"&o\"RF.F/F.FFF.F.*(\"&_*HF.F/F.F1F.
F)*(\"%%G\"F.FEF.F1F.F.*(\"%-VF.FOF.FLF.F)*(\"%#\\$F.FFF.F0F.F.*&\"$t(
F.FboF.F)*&\"$\")*F.F6F.F)F.F]qF;Ffv!\"'F.*,\"ensU@oQ^8iKLPBCyI\\\\*f8
.+DVJI6K,#F)FaqFhn,0*(\"$o(F.F5F.F1F.F)*&\"#bF.FEF.F)*&\"#vF.F0F.F.*(
\"$0\"F.FLF.F1F.F.*(F`xF.FOF.FFF.F)*&Fh\\lF.F/F.F.*(\"%!G\"F.F5F.FFF.F
.F.F]qFhnFfv!\"&F.*,\"O/VJX:#>^bRNUX2\"*4$>hK+;SVF)FaqF7,**&FhyF.F5F.F
)*(\"#UF.F1F.FFF.F)*&\"#LF.FOF.F.*&\"#DF.FLF.F.F.F]qF7Ffv!\"%F)*,\"BW<
B(yioUyC8%QhRsz(F)FaqF2,&FFF.F1F)F.F]qF2Ffv!\"$F)**\"7;?ylNV2\">>O$F)F
aqFBF]qFBFfv!\"#F)" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 15 "numerator=0
 [2]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 755 "factor(243/4194304
*g^5*a*e+45/2097152*a^3*g^3*e+3/4194304*a^5*e*g-27/32768*e^2*g^3-2187/
2147483648*g^8*a+243/8388608*g^6*e-1/2147483648*a^8*g+81/2097152*b*g^5
*a^2-1/73728*a^5*b^2-9/8192*b*g^2*a^2*e-9/32768*e^2*a^2*g-729/53687091
2*g^7*a^2-189/1073741824*g^4*a^5+1/432*b^3*a^3-1/32768*e^2*a^3+15/1048
576*b*g^3*a^4+135/4194304*b*g^4*a^3-1/24576*b*a^4*e-3/536870912*g^2*a^
7-567/536870912*g^6*a^3+1/25165824*e*a^6-567/1073741824*g^5*a^4-21/536
870912*g^3*a^6+81/4194304*b*g^6*a+405/8388608*a^2*g^4*e-1/57982058496*
a^9+1/128*e^3-729/2147483648*g^9+1/64*a*b*e^2-1/8192*a^4*b^2*g-3/8192*
a^3*b^2*g^2-3/8192*a^2*b^2*g^3-9/8192*b*g^3*e*a+1/2097152*b*a^6*g+45/8
388608*a^4*g^2*e+1/96*e*a^2*b^2+15/4194304*b*g^2*a^5-3/8192*b*a^3*e*g-
27/32768*g^2*a*e^2+1/37748736*b*a^7);" }}{PARA 11 "" 1 "" {XPPMATH 20 
"6#,$*&\",'\\e?)z&!\"\",.*&\"$o(\"\"\"%\"eGF*F**(\"$7&F*%\"bGF*%\"aGF*
F**$)F/\"\"$F*F&*(\"\"*F*)F/\"\"#F*%\"gGF*F&*&\"#FF*)F7F2F*F&*(F9F*)F7
F6F*F/F*F&F2F*" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 51 "solve(768
*e+512*b*a-a^3-9*a^2*g-27*g^3-27*g^2*a,e);" }}{PARA 11 "" 1 "" 
{XPPMATH 20 "6#,,*&#\"\"#\"\"$\"\"\"*&%\"bGF(%\"aGF(F(!\"\"*&#F(\"$o(F
(*$)F+F'F(F(F(*&#F'\"$c#F(*&)F+F&F(%\"gGF(F(F(*&#\"\"*F4F(*$)F7F'F(F(F
(*&F9F(*&)F7F&F(F+F(F(F(" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 17 
"D2:=eval(D1,e=%);" }}{PARA 12 "" 1 "" {XPPMATH 20 "6#>%#D2G,<*&),&*$)
%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F.!\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F
-*&%\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF-F-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;
F,F0*(\"#;F0,.*&#\"#6\"\"'F-*&)F2F,F-F;F-F-F-*&#\"#:F,F-*&)F;F,F-F2F-F
-F-*&#\"#<FHF-*$)F2F4F-F-F0*&#\"#8F,F-*$)F;F4F-F-F0*&#FCF4F-*&F6F-F2F-
F-F0*&#FCF4F-*&F6F-F;F-F-F-F-,&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F-*&FAF0F
2F,F0F-F*F-F3F-F-*(,,*&#F,F4F-FfnF-F0*&#F-\"$o(F-FSF-F-*&#F4\"$c#F-FIF
-F-*&#\"\"*FfoF-FXF-F-*&FhoF-FNF-F-F-F+F-F7F-F-**\"$7&F0,V**\"$/$F-F^o
F-FOF-F2F-F0**\"#'*F-F6F-FJF-FOF-F0**\"$#>F-F6F-F2F-FYF-F-**\"#kF-F6F-
FTF-F;F-F0*(\"\"&F-)F2FgpF-F;F-F0*(\"#[F-F6F-)F2F8F-F-*(\"#!)F-F6F-)F;
F8F-F0*(\"#9F-FTF-FYF-F-*(\"\"(F-FJF-F^qF-F0*(FioF-)F;FgpF-F2F-F0*$)F2
FHF-F-*&FHF-)F;FHF-F-*&\"%O:F-)F^oF,F-F-*&FjqF-),.*&#\"#DFcoF-FIF-F0*&
#F-FfoF-FNF-F0*&#\"#BFcoF-FSF-F-*&#FfrFfoF-FXF-F-*&#F-F4F-FfnF-F0*&#F-
F4F-FinF-F0F,F-F-*(\"$7\"F-F^oF-FTF-F-*(\"$O$F-F^oF-FYF-F-**\"$w\"F-F^
rF-FJF-F;F-F-*(\"%sIF-F^oF-F^rF-F0*(\"$S#F-F^rF-FYF-F0*(F]qF-F^rF-FTF-
F0**\"%C5F-F6F-F^rF-F;F-F-**FisF-F6F-F^oF-F;F-F0**FisF-F^oF-F6F-F2F-F-
**FisF-F2F-F^rF-F6F-F0**\"$W\"F-F^rF-FOF-F2F-F-**F^tF-F^oF-FJF-F;F-F0F
-,(*(F,F-F;F-F2F-F0*$FOF-F-*$FJF-F-F0F.FgpF-*(F;F-)F+FgpF-F.F-F-*,FCF0
FDF-FjnF0F+F8F.F,F-*(F^rF-F<F-F3F-F-*,F\\pF0,V**\"$[%F-F^oF-FOF-F2F-F0
*(F]pF-F`tF0F;F,F-**FcpF-F6F-FJF-FOF-F0**\"$G\"F-F6F-F2F-FYF-F-**F_uF-
F6F-FTF-F;F-F-*(F,F-FhpF-F;F-F0*(\"#KF-F6F-F[qF-F0*(FcuF-F6F-F^qF-F0*&
F[qF-FOF-F0*(F8F-FTF-FYF-F-*&FJF-F^qF-F0*(F,F-FdqF-F2F-F0FeqF-*$FhqF-F
-*&FisF-F[rF-F-*&FisF-F]rF-F-*(FepF-F^oF-FTF-F0*(FcpF-F^oF-FYF-F-**Fep
F-F^rF-FJF-F;F-F-*(\"%[?F-F^oF-F^rF-F0*(FepF-F^rF-FYF-F0*(FepF-F^rF-FT
F-F0*(F]pF-F`tF0F2F,F-**FepF-F^rF-FOF-F2F-F-**\"$?$F-F^oF-FJF-F;F-F-*,
F,F-F]pF-F`tF0F2F-F;F-F0F-F`tF0F+F,F.F8F-*,\"%'4%F0,\\p**FfoF-FOF-FJF-
F^oF-F-**F_uF-FTF-F;F-F^rF-F-**F`vF-F6F-FOF-F^rF-F0**F`vF-F^oF-F2F-F^r
F-F0**F_uF-F2F-FYF-F^rF-F0**F`vF-FJF-F6F-F^oF-F-**\"&S-\"F-F^oF-F;F-F^
rF-F-**F,F-F]pF-F`tF0F2F4F0*(FbqF-FhpF-FOF-F-*&F[qF-FYF-F0*(FGF-FTF-F^
qF-F0*&FfqF-F;F-F0*(FgpF-FdqF-FJF-F-*(FgpF-F2F-FhqF-F-*&F4F-)F;FbqF-F0
*$)F2FbqF-F0**F_uF-F6F-FTF-FOF-F-**F_uF-F6F-FJF-FYF-F-**FcpF-F6F-F2F-F
^qF-F0**FcpF-F6F-F[qF-F;F-F0*(FepF-F6F-FhpF-F-*(FepF-F6F-FdqF-F-*(FfvF
-F^qF-F^oF-F0*(FepF-F[qF-F^oF-F-*(FdsF-F[rF-F2F-F-*(\"%orF-F[rF-F;F-F0
*(FcpF-F^qF-F^rF-F-*(FepF-F[qF-F^rF-F-**F`vF-FJF-F6F-F^rF-F0**\"$%QF-F
TF-F;F-F^oF-F0**F`vF-F6F-FOF-F^oF-F-*,FivF-F2F-F6F-F^oF-F;F-F0*,FivF-F
2F-F6F-F^rF-F;F-F-*,FHF-F]pF-F`tF0F2F,F;F-F-*,FHF-F]pF-F`tF0F2F-F;F,F0
*(FisF-F]rF-F2F-F0*(FdsF-F]rF-F;F-F0**F,F-F]pF-F`tF0F;F4F-**FfoF-FOF-F
JF-F^rF-F0**F]yF-F2F-FYF-F^oF-F-F-F`tF0F+F-F.FgpF-**\"&%Q;F0,\\u**\"$#
**F-FdqF-F2F-F^oF-F0**\"%;7F-FTF-FYF-F^oF-F-**\"$C#F-FhpF-F^oF-F;F-F0*
*\"%WhF-F6F-F^qF-F^oF-F0*(\"#7F-)F;FAF-F2F-F0*(F4F-)F2FAF-F;F-F0**\"$o
$F-F6F-FdqF-FJF-F0*(F\\pF-FhpF-)F6F,F-F0*(F8F-F[xF-FJF-F0*(\"#?F-F^qF-
FhpF-F0**\"$g&F-F6F-FYF-F[qF-F-**FfsF-F6F-F^qF-FTF-F0*(F8F-FOF-F]xF-F-
*(F\\pF-F[[lF-FdqF-F-**\"%gDF-F2F-F[[lF-F^qF-F0*(\"#GF-FhqF-FTF-F-*(\"
#5F-FdqF-F[qF-F0*(FdzF-FYF-FfqF-F-**\"$+%F-F6F-FhqF-F2F-F-*(F^sF-F6F-F
[xF-F0*&FgpF-)F;FioF-F-*&FiyF-)F^rF4F-F0**FivF-F[rF-FJF-F;F-F-**\"&K%=
F-FYF-F^oF-F^rF-F0**\"$![F-FdqF-F2F-F^rF-F-**\"$/(F-FTF-FYF-F^rF-F0**F
dsF-FOF-F2F-F]rF-F0**FjpF-F[qF-FOF-F^rF-F0*(F]pF-F`tF0F;FgpF0**FivF-FJ
F-F;F-F]rF-F0*,F,F-F]pF-F`tF0F2F4F;F,F0*,Fd\\lF-F6F-FOF-FJF-F^oF-F0*,F
d\\lF-F6F-FYF-F^oF-F2F-F-*,F4F-F]pF-F`tF0F2F8F;F-F-*,FbzF-F6F-FOF-FJF-
F^rF-F-*(\"&OV\"F-F[rF-FYF-F-*(\"$G&F-FhqF-F^oF-F-*(FisF-F[rF-FTF-F-*(
F]qF-F^oF-FfqF-F-*(F`sF-F^rF-FhqF-F0*(FisF-F]rF-FTF-F-*(FCF-F^rF-FfqF-
F0*.FepF-F]pF-F`tF0F2F-F;F-F^rF-F0**FiyF-F2F-F6F-F]rF-F-**FivF-F6F-F^q
F-F^rF-F-**\"$3#F-FJF-F^qF-F^oF-F0**F\\\\lF-FJF-F^qF-F^rF-F-*(F]pF-F`t
F0F2FgpF0**FivF-FTF-F^rF-F^oF-F0**FiyF-F6F-F[rF-F;F-F0**FiyF-F2F-F6F-F
[rF-F-**F\\\\lF-F[qF-FOF-F^oF-F0**F`zF-FhpF-F;F-F^rF-F-**F`vF-F6F-F[qF
-F^rF-F0**FiyF-F6F-F]rF-F;F-F0**\"&c%>F-FOF-F2F-F[rF-F0*&FiyF-)F^oF4F-
F-*.FepF-F]pF-F`tF0F2F-F;F-F^oF-F-*(FbzF-F]rF-FYF-F-*(\"&_\"\\F-F[rF-F
^rF-F0*(F`_lF-F^oF-F]rF-F-**Fe[lF-F[qF-F[[lF-F;F-F-**\"%?^F-FTF-F[[lF-
FOF-F0**Fd_lF-FJF-F[[lF-FYF-F-**F]qF-F6F-FfqF-F;F-F0*,FiyF-FOF-F2F-F^o
F-F^rF-F-*,FbzF-FJF-F;F-F^rF-F^oF-F-*,F`vF-F6F-FTF-F^rF-F;F-F-*,F4F-F]
pF-F`tF0F2F-F;F8F-*,F,F-F]pF-F`tF0F2F,F;F4F0*,\"&oF$F-F6F-F^oF-F^rF-F;
F-F-*,F]`lF-F2F-F6F-F^oF-F^rF-F0*,FbwF-F6F-FYF-F^rF-F2F-F0*,FcuF-F]pF-
F`tF0F;F,F^oF-F0*,FcuF-F]pF-F`tF0F;F,F^rF-F-*,FcuF-F]pF-F`tF0F2F,F^oF-
F0*,FcuF-F]pF-F`tF0F2F,F^rF-F-*,FbzF-F6F-FTF-F^oF-F;F-F-**F_^lF-F6F-FO
F-FhpF-F0*(FjpF-F6F-F]xF-F-F-,**(F4F-FJF-F;F-F0*(F4F-FOF-F2F-F-FSF-FXF
0F0F.FHF0" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevaluate polynomia
l [3]" }}}{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 11 "factor(D2);" }}
{PARA 12 "" 1 "" {XPPMATH 20 "6#,$*(\")_:JG!\"\",2*&\"$#>\"\"\"%\"yGF*
F&*&F)F*)%\"xG\"\"#F*F**(\"#kF*)F+F/F*%\"bGF*F**(\"\"*F*)%\"gGF/F*F2F*
F***\"\"'F*F7F*%\"aGF*F2F*F***\"#'*F*F:F*F.F*F+F*F***F<F*F.F*F7F*F+F*F
**&)F:F/F*F2F*F*F*,2*&\"$%QF*F+F*F**&FBF*F-F*F**(\"$G\"F*F2F*F3F*F&*(F
5F*F6F*F2F*F***F9F*F7F*F:F*F2F*F***F<F*F:F*F.F*F+F*F&**F<F*F.F*F7F*F+F
*F*F>F*F/F*" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 63 "The polynomial fac
tors, so case D is finished [5]. Now, case A." }}}{EXCHG {PARA 0 "> " 
0 "" {MPLTEXT 1 0 101 "solve(32*e*a-160*e*g-2*a^3*g+4*g^2*a^2+2*a*g^3-
a^4-3*g^4+32*j*a+96*j*g-64*b*g*a+32*b*g^2+32*b*a^2,e);" }}{PARA 11 "" 
1 "" {XPPMATH 20 "6#,$*(\"#K!\"\",6*(\"\"#\"\"\"%\"aGF*)%\"gG\"\"$F*F&
*$)F+\"\"%F*F**(F)F*)F+F.F*F-F*F**(F1F*)F-F)F*)F+F)F*F&*(\"#'*F*%\"jGF
*F-F*F&**\"#kF*%\"bGF*F-F*F+F*F**&F.F*)F-F1F*F**(F%F*F9F*F+F*F&*(F%F*F
<F*F5F*F&*(F%F*F<F*F6F*F&F*,&F+F**&\"\"&F*F-F*F&F&F*" }}}{EXCHG {PARA 
0 "> " 0 "" {MPLTEXT 1 0 17 "A8:=eval(A7,e=%);" }}{PARA 12 "" 1 "" 
{XPPMATH 20 "6#>%#A8G,<*&),&*$)%\"xG\"\"#\"\"\"F-%\"yGF-F,F-,&F)F-F.!
\"\"F-F-*(%\"aGF-F+F-)F.\"\"$F-F-*&%\"bGF-)F.\"\"%F-F-*(,&F2F-%\"gGF-F
-)F+F4F-)F.F,F-F-*(,,*&\"\")F0F;F,F0*(\"#;F0,2*&)F2F,F-F;F-F0*(\"\"&F-
)F;F,F-F2F-F-*$)F2F4F-F0*&F4F-)F;F4F-F0*(F,F-,6*(F,F-F2F-FMF-F0*$)F2F8
F-F-*(F,F-FKF-F;F-F-*(F8F-FIF-FFF-F0*(\"#'*F-%\"jGF-F;F-F0**\"#kF-F6F-
F;F-F2F-F-*&F4F-)F;F8F-F-*(\"#KF-FWF-F2F-F0*(FgnF-F6F-FIF-F0*(FgnF-F6F
-FFF-F0F-,&F2F-*&FHF-F;F-F0F0F-*&FYF-FWF-F0*(FCF-F6F-F2F-F-*(FCF-F6F-F
;F-F0F-,&F2F-F;F0F0F-F6F-*(F8F0F;F-F2F-F-*&FAF0F2F,F0F-F*F-F3F-F-*,Fgn
F0FOF-FjnF0F+F-F.F8F-**\"$7&F0,V**\"%C5F-F6F-FWF-F;F-F-**FVF-F6F-FFF-F
IF-F0**\"$#>F-F6F-F2F-FMF-F-**\"$W\"F-FWF-FIF-F2F-F-**FYF-F6F-FKF-F;F-
F0**\"$w\"F-FWF-FFF-F;F-F-*(\"#!)F-FWF-FKF-F0*(FHF-)F2FHF-F;F-F0*(\"#[
F-F6F-FRF-F-*(FapF-F6F-FenF-F0*(\"#9F-FKF-FMF-F-*(\"\"(F-FFF-FenF-F0*(
\"\"*F-)F;FHF-F2F-F0*$)F2\"\"'F-F-*(\"$S#F-FWF-FMF-F0*&F`qF-)F;F`qF-F-
*&\"%O:F-)FWF,F-F-*.F\\qF-F,F0FOF-FjnF0F2F,F;F-F0*.\"#>F-F,F0FOF-FjnF0
F;F,F2F-F0*,FgnF-FOF-FjnF0F6F-F2F-F-**FgoF-F2F-FWF-F6F-F0**F4F-F,F0FOF
,Fjn!\"#F-*,FjpF-F,F0FOF-FjnF0F2F4F-*,\"#@F-F,F0FOF-FjnF0F;F4F-**FVF-F
OF-FjnF0FWF-F0*,FgnF-F6F-FOF-FjnF0F;F-F0F-,(*(F,F-F;F-F2F-F0*$FIF-F-*$
FFF-F-F0F.FHF-*(F;F-)F+FHF-F.F-F-*,FCF0FDF-F_oF0F+F8F.F,F-*(FWF-F<F-F3
F-F-*,FdoF0,V**FjoF-F6F-FFF-FIF-F0**\"$G\"F-F6F-F2F-FMF-F-**FYF-FWF-FI
F-F2F-F-**F`sF-F6F-FKF-F;F-F-**FYF-FWF-FFF-F;F-F-*(FYF-FWF-FKF-F0*(F,F
-FcpF-F;F-F0*(FgnF-F6F-FRF-F0*(FgnF-F6F-FenF-F0*&FRF-FIF-F0*(F8F-FKF-F
MF-F-*&FFF-FenF-F0*(F,F-F]qF-F2F-F0F^qF-*(FYF-FWF-FMF-F0*$FdqF-F-*&Fgo
F-FgqF-F-*,\"#5F-FOF-FjnF0F2F,F;F-F-*,FhpF-FOF-FjnF0F;F,F2F-F0*,F,F-Fe
oF-FdrF0F2F-F;F-F0*(FeoF-FdrF0F;F,F-*(FeoF-FdrF0F2F,F-*&FOF,FjnF^rF-**
F,F-FOF-FjnF0F2F4F0**F`qF-FOF-FjnF0F;F4F-**FYF-FOF-FjnF0FWF-F0F-FdrF0F
+F,F.F8F-*,\"%'4%F0,\\p**\"%[?F-F6F-FIF-FWF-F0**F`sF-FKF-F;F-FWF-F-**F
`sF-F2F-FMF-FWF-F0**\"$c#F-FIF-FFF-FWF-F0*,FjtF-F2F-F6F-FWF-F;F-F-*.F`
sF-F2F-F6F-FOF-FjnF0F;F-F0**F,F-F2F8FOF-FjnF0F-**F4F-FOF,FjnF^rF2F-F-*
*FjpF-FOF,FjnF^rF;F-F0*(FjpF-FcpF-FIF-F-*&FRF-FMF-F0*(\"#6F-FKF-FenF-F
0*&F_qF-F;F-F0*(FHF-F]qF-FFF-F-*(FHF-F2F-FdqF-F-*(FjoF-FenF-FWF-F-*(FY
F-FRF-FWF-F-*(FgoF-FgqF-F2F-F0*(\"%sIF-FgqF-F;F-F0*&F4F-)F;FjpF-F0*$)F
2FjpF-F0**F`sF-F6F-FKF-FIF-F-**F`sF-F6F-FFF-FMF-F-**FjoF-F6F-F2F-FenF-
F0**FjoF-F6F-FRF-F;F-F0*(FYF-F6F-FcpF-F-*(FYF-F6F-F]qF-F-*,FYF-F6F-F;F
,FOF-FjnF0F-*,FAF-F;F,F2F,FOF-FjnF0F-*,FYF-FOF-FjnF0F2F-FWF-F0*,\"$?$F
-FOF-FjnF0F;F-FWF-F-*,\"#7F-F2F4F;F-FOF-FjnF0F0*,FcwF-F2F-F;F4FOF-FjnF
0F-*,FYF-F2F,F6F-FOF-FjnF0F-*,F`qF-FeoF-FdrF0F2F,F;F-F-*,F`qF-FeoF-Fdr
F0F2F-F;F,F0**F,F-FeoF-FdrF0F;F4F-**F,F-FeoF-FdrF0F2F4F0**F`tF-F;F8FOF
-FjnF0F0**F]uF-FFF-F6F-FWF-F0F-FdrF0F+F-F.FHF-**\"&%Q;F0,\\u**FjtF-F6F
-FenF-FWF-F-*(FcwF-)F;FAF-F2F-F0*(F4F-)F2FAF-F;F-F0**\"$o$F-F6F-F]qF-F
FF-F0*(FdoF-FcpF-)F6F,F-F0*,\"%WhF-F6F-FIF-FFF-FWF-F-**FepF-FOF,FjnF^r
FWF-F0**FhpF-FOF,FjnF^rF;F4F-*,\"#LF-F,F0F;F`qFOF-FjnF0F-*(FOF,FjnF^rF
2F4F-**FfqF-FOF-FjnF0FWF,F-*,FHF-F,F0FOF-FjnF0F2F`qF-*(F8F-FdvF-FFF-F0
*(\"#?F-FenF-FcpF-F0*(F,F0FOF4Fjn!\"$F-**\"$g&F-F6F-FMF-FRF-F-**FbqF-F
6F-FenF-FKF-F0**F]uF-F6F-FRF-FWF-F0*(F8F-FIF-FfvF-F-*(FdoF-FgxF-F]qF-F
-*,\"#JF-F;FHF2F-FOF-FjnF0F0*,\"#QF-F2F4F;F4FOF-FjnF0F-**\"%gDF-F2F-Fg
xF-FenF-F0*,F]uF-F6F-FKF-FWF-F;F-F-*(\"#GF-FdqF-FKF-F-*(F`tF-F]qF-FRF-
F0*(FcwF-FMF-F_qF-F-**\"$+%F-F6F-FdqF-F2F-F-**\"$C#F-FcpF-F;F-FWF-F-**
FjtF-FFF-F;F-FgqF-F0*(\"$7\"F-F6F-FdvF-F0**FhzF-FFF-FenF-FWF-F-*(\"$O$
F-FWF-FdqF-F0*(FixF-FgqF-FMF-F-*&FHF-)F;F\\qF-F-*&F]xF-)FWF4F-F0*(FgoF
-FgqF-FKF-F-*(FCF-FWF-F_qF-F0*,FjpF-F2FHFOF-FjnF0F;F-F0*,FjoF-F6F-F;F8
FOF-FjnF0F0*,\"$w&F-F;F4FOF-FjnF0FWF-F0*,F8F-FOF,FjnF^rF2F,F;F-F-*.\"#
8F-F,F0F2F,F;F8FOF-FjnF0F0*,FCF-F6F-FOF,FjnF^rF;F-F0*,FCF-F2F-F6F-FOF,
FjnF^rF-*.\"#DF-F,F0F2F8F;F,FOF-FjnF0F0*,F`sF-F2F4FWF-FOF-FjnF0F0*,Fjq
F-F;F,F2F-FOF,FjnF^rF0*,F4F-FeoF-FdrF0F2F8F;F-F-*,F,F-FeoF-FdrF0F2F4F;
F,F0*,F4F-FeoF-FdrF0F2F-F;F8F-*,F,F-FeoF-FdrF0F2F,F;F4F0*,FgnF-FeoF-Fd
rF0F;F,FWF-F-**F]xF-F6F-FgqF-F;F-F0**F]xF-F2F-F6F-FgqF-F-**FazF-FRF-Fg
xF-F;F-F-**\"%?^F-FKF-FgxF-FIF-F0**F^]lF-FFF-FgxF-FMF-F-*.F[\\lF-F6F-F
;F,F2F,FOF-FjnF0F0*.FdoF-F;F,F2F-FOF-FjnF0FWF-F-*.FjoF-F2F,F;F-FWF-FOF
-FjnF0F-*0F,F-FeoF-FdrF0F2F-F;F-FOF-FjnF0F-*.FgoF-F6F-FOF-FjnF0FWF-F;F
-F-*.FgoF-F2F-F6F-FOF-FjnF0FWF-F0*.F[\\lF-F6F-F;F4FOF-FjnF0F2F-F-*(Feo
F-FdrF0F;FHF0*.FYF-FeoF-FdrF0F2F-F;F-FWF-F0*(FeoF-FdrF0F2FHF0*,\"&S-\"
F-F6F-FMF-FWF-F2F-F0**FepF-FRF-FIF-FWF-F0**\"$/(F-FKF-FMF-FWF-F0**FapF
-F6F-F_qF-F;F-F0*,FgnF-FeoF-FdrF0F2F,FWF-F-**\"$3#F-F6F-FIF-FcpF-F0**
\"$![F-F]qF-F2F-FWF-F-**FbvF-FIF-F2F-FgqF-F0*(FepF-F6F-FfvF-F-*.FjoF-F
6F-F2F4FOF-FjnF0F;F-F-*,FeoF-FdrF0F;F,FOF-FjnF0F0*,FeoF-FdrF0F2F,FOF-F
jnF0F0F-,**(F4F-FFF-F;F-F0*(F4F-FIF-F2F-F-FJF-*$FMF-F0F0F.F`qF0" }}}
{EXCHG {PARA 0 "" 0 "" {TEXT -1 25 "reevaluate polynomial [3]" }}}
{EXCHG {PARA 0 "> " 0 "" {MPLTEXT 1 0 11 "factor(A8);" }}{PARA 12 "" 
1 "" {XPPMATH 20 "6#,$**\"%[?!\"\",>*(\"#S\"\"\"%\"gGF*%\"yGF*F**(%\"a
GF*)F,\"\"#F*)F+F0F*F&*()F.F0F*F/F*F+F*F&*&)F.\"\"$F*F/F*F**&F/F*)F+F6
F*F**(\"\")F*F.F*)%\"xGF0F*F**(\"#KF*F/F*%\"jGF*F&*(F)F*F;F*F+F*F&**\"
#?F*F<F*F1F*F,F*F&**\"\"%F*F3F*F<F*F,F*F***F:F*F.F*F/F*%\"bGF*F&*(F:F*
F.F*F,F*F&**\"#CF*F/F*F+F*FFF*F&*,\"#;F*F.F*F<F*F+F*F,F*F&F*,>*(\"#!)F
*F+F*F,F*F&F-F&F2F&F4F*F7F**(FKF*F.F*F;F*F**(F>F*F/F*F?F*F&*(FNF*F;F*F
+F*F&**FBF*F<F*F1F*F,F*F&**FDF*F3F*F<F*F,F*F&**FKF*F.F*F/F*FFF*F&*(FKF
*F.F*F,F*F***FKF*F/F*F+F*FFF*F**,FIF*F.F*F<F*F+F*F,F*F*F0,&F.F**&\"\"&
F*F+F*F&!\"$F*" }}}{EXCHG {PARA 0 "" 0 "" {TEXT -1 22 "polynomial fact
ors [5]" }}}}{MARK "75 0 0" 22 }{VIEWOPTS 1 1 0 1 1 1803 1 1 1 1 }
{PAGENUMBERS 0 1 2 33 1 1 }
