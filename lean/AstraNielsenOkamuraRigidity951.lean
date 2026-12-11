import Init

namespace Astra951

set_option maxHeartbeats 8000000

variable {F : Type} [Lean.Grind.Field F] [Lean.Grind.IsCharP F 0]

set_option linter.unusedVariables false in
def row0 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := -2*b*v1 + 5*b*v4 + v0*(3 - 3*c)

set_option linter.unusedVariables false in
def row1 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 4*b*v0 + 8*b*v5 + v1*(10 - 16*c) + v4*(12*c - 2)

set_option linter.unusedVariables false in
def row2 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 20*b*v1 + 2*b*v3 - 11*b*v4 + 5*b*v6 + c*v0 + 14*c*v5 + v2*(7 - 11*c)

set_option linter.unusedVariables false in
def row3 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 16*b*v2 - 10*b*v5 + 2*b*v7 + 6*c*v1 + 2*c*v3 - 4*c*v4 + v6*(4*c + 2)

set_option linter.unusedVariables false in
def row4 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := b*v6 + 5*c*v2 - 4*c*v5 + 2*c*v7

set_option linter.unusedVariables false in
def row5 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 2*b*v0 - 4*b*v2 + 5*b*v5 + v1*(c + 1)

set_option linter.unusedVariables false in
def row6 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 4*b*v1 - 4*b*v3 + 2*b*v4 + 6*b*v6 + 2*c*v0 + v2*(6 - 10*c) + v5*(16*c - 4)

set_option linter.unusedVariables false in
def row7 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 14*b*v2 - 11*b*v5 + b*v7 + 5*c*v1 + 2*c*v4 + v3*(5 - 11*c) + v6*(20*c - 4)

set_option linter.unusedVariables false in
def row8 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := 12*b*v3 - 16*b*v6 + 8*c*v2 + 4*c*v7

set_option linter.unusedVariables false in
def row9 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) : F := -3*b*v7 + 5*c*v3 - 2*c*v6

private theorem lin399 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h0 : row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h1 : row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h2 : row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h3 : row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h4 : row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h5 : row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h6 : row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h7 : row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h8 : row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h9 : row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) : 71*v0 - 51*v2 + 62*v5 = 0 := by
  have eqn : 18 * (71*v0 - 51*v2 + 62*v5) = (6*(768*b^2*c + 192*b^2 + 768*c^3 + 320*c^2 + 96*c + 71)) * row0 c b v0 v1 v2 v3 v4 v5 v6 v7 + (192*b*(-36*b^2 - 36*c^2 + 2*c + 1)) * row1 c b v0 v1 v2 v3 v4 v5 v6 v7 + (4*(-2304*b^2*c + 576*b^2 - 2304*c^3 + 960*c^2 + 512*c + 27)) * row2 c b v0 v1 v2 v3 v4 v5 v6 v7 + (192*b*(60*b^2 + 60*c^2 - 14*c - 25)) * row3 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*(6912*b^2*c - 9024*b^2 + 6912*c^3 - 10944*c^2 + 480*c + 1151)) * row4 c b v0 v1 v2 v3 v4 v5 v6 v7 + (192*b*(72*b^2 + 72*c^2 - 52*c - 11)) * row5 c b v0 v1 v2 v3 v4 v5 v6 v7 + (11520*b^2*c + 2880*b^2 + 11520*c^3 - 5952*c^2 - 3040*c - 279) * row6 c b v0 v1 v2 v3 v4 v5 v6 v7 + (192*b*(-48*b^2 - 48*c^2 + 40*c + 13)) * row7 c b v0 v1 v2 v3 v4 v5 v6 v7 + (-6912*b^2*c + 4416*b^2 - 6912*c^3 + 10944*c^2 - 480*c - 1151) * row8 c b v0 v1 v2 v3 v4 v5 v6 v7 + (64*b*(72*b^2 + 72*c^2 - 84*c - 37)) * row9 c b v0 v1 v2 v3 v4 v5 v6 v7 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9
    grind only
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9] at eqn
  grind only

private theorem lin449 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h0 : row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h1 : row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h2 : row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h3 : row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h4 : row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h5 : row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h6 : row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h7 : row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h8 : row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h9 : row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) : 57612*v1 - 374170*v3 - 82065*v4 + 300577*v6 = 0 := by
  have eqn : 2 * (57612*v1 - 374170*v3 - 82065*v4 + 300577*v6) = (672*b*(-1008*b^2 - 1008*c^2 + 728*c + 537)) * row0 c b v0 v1 v2 v3 v4 v5 v6 v7 + (-241920*b^2*c - 278208*b^2 - 241920*c^3 - 6720*c^2 + 340240*c + 82065) * row1 c b v0 v1 v2 v3 v4 v5 v6 v7 + (192*b*(-1008*b^2 - 1008*c^2 - 280*c + 825)) * row2 c b v0 v1 v2 v3 v4 v5 v6 v7 + (-628992*b^2*c - 30912*b^2 - 628992*c^3 + 133056*c^2 + 883728*c + 1241) * row3 c b v0 v1 v2 v3 v4 v5 v6 v7 + (32*b*(33264*b^2 + 33264*c^2 - 11928*c - 55561)) * row4 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*(-532224*b^2*c + 786240*b^2 - 532224*c^3 + 1127616*c^2 - 321520*c - 352713)) * row5 c b v0 v1 v2 v3 v4 v5 v6 v7 + (48*b*(13104*b^2 + 13104*c^2 - 9688*c - 6441)) * row6 c b v0 v1 v2 v3 v4 v5 v6 v7 + (4*(48384*b^2*c + 77952*b^2 + 48384*c^3 + 16128*c^2 - 70176*c - 37417)) * row7 c b v0 v1 v2 v3 v4 v5 v6 v7 + (16*b*(15120*b^2 + 15120*c^2 + 1848*c - 16211)) * row8 c b v0 v1 v2 v3 v4 v5 v6 v7 + (6*(112896*b^2*c + 13888*b^2 + 112896*c^3 - 17472*c^2 - 172592*c - 8177)) * row9 c b v0 v1 v2 v3 v4 v5 v6 v7 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9
    grind only
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9] at eqn
  grind only

private theorem lin774 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h0 : row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h1 : row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h2 : row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h3 : row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h4 : row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h5 : row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h6 : row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h7 : row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h8 : row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h9 : row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) : -2*v0 + v2 = 0 := by
  have eqn : 2084166 * (-2*v0 + v2) = (6*(49996800*b^4 + 80947200*b^2*c^2 - 21570720*b^2*c - 3572856*b^2 + 30950400*c^4 + 19696480*c^3 - 418408*c^2 - 248115*c - 231574)) * row0 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*b*(-57139200*b^2*c + 20667360*b^2 - 57139200*c^3 - 14251040*c^2 - 9892336*c - 1703723)) * row1 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*(42854400*b^4 - 142848000*b^2*c^2 + 17526720*b^2*c - 6563088*b^2 - 185702400*c^4 + 36573120*c^3 + 100992848*c^2 - 603350*c + 148869)) * row2 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*b*(247603200*b^2*c + 38565600*b^2 + 247603200*c^3 - 21748000*c^2 - 198799984*c + 438221)) * row3 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*(-235699200*b^4 + 42854400*b^2*c^2 - 217944480*b^2*c + 213076104*b^2 + 278553600*c^4 - 379838880*c^3 - 141649512*c^2 + 143173669*c - 546952)) * row4 c b v0 v1 v2 v3 v4 v5 v6 v7 + (6*b*(171417600*b^2*c - 95662560*b^2 + 171417600*c^3 - 213115360*c^2 + 30749488*c + 7063007)) * row5 c b v0 v1 v2 v3 v4 v5 v6 v7 + (-278553600*b^4 + 185702400*b^2*c^2 + 424010400*b^2*c + 43400952*b^2 + 464256000*c^4 - 137858400*c^3 - 282026840*c^2 + 2135987*c) * row6 c b v0 v1 v2 v3 v4 v5 v6 v7 + (12*b*(-38092800*b^2*c - 18307680*b^2 - 38092800*c^3 + 16610720*c^2 + 28477776*c - 119315)) * row7 c b v0 v1 v2 v3 v4 v5 v6 v7 + (-107136000*b^4 - 385689600*b^2*c^2 + 103666080*b^2*c + 108193080*b^2 - 278553600*c^4 + 379838880*c^3 + 141649512*c^2 - 143173669*c + 546952) * row8 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(-57139200*b^2*c + 1950240*b^2 - 57139200*c^3 - 64712160*c^2 + 72335024*c + 199591)) * row9 c b v0 v1 v2 v3 v4 v5 v6 v7 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9
    grind only
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9] at eqn
  grind only

private theorem lin849 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h0 : row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h1 : row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h2 : row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h3 : row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h4 : row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h5 : row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h6 : row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h7 : row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h8 : row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h9 : row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) : 90177804979*v1 + 57820895125*v3 - 1518216980*v4 = 0 := by
  have eqn : 9 * (90177804979*v1 + 57820895125*v3 - 1518216980*v4) = (6*b*(-184674508800*b^2*c + 174739737120*b^2 - 184674508800*c^3 + 574867839520*c^2 - 52420890064*c - 84104937059)) * row0 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(-900288230400*b^4 - 1246552934400*b^2*c^2 - 276962884000*b^2*c + 314046159128*b^2 - 346264704000*c^4 + 61607048800*c^3 + 341021327080*c^2 - 90413658405*c + 2277325470)) * row1 c b v0 v1 v2 v3 v4 v5 v6 v7 + (4*b*(-1108047052800*b^2*c + 267807365280*b^2 - 1108047052800*c^3 + 360144619680*c^2 + 500334994576*c - 93979521207)) * row2 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(1500480384000*b^4 + 600192153600*b^2*c^2 - 209170690720*b^2*c - 961313810600*b^2 - 900288230400*c^4 + 375631920480*c^3 + 841054891688*c^2 - 446377310365*c + 69385074150)) * row3 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(4986211737600*b^2*c - 3996217286880*b^2 + 4986211737600*c^3 - 5565950611680*c^2 - 3106019784912*c + 2241676820773)) * row4 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(1800576460800*b^4 + 277011763200*b^2*c^2 + 1263696499520*b^2*c - 1152311529616*b^2 - 1523564697600*c^4 + 3541348774720*c^3 - 2235351728048*c^2 + 103040501058*c + 247760160237)) * row5 c b v0 v1 v2 v3 v4 v5 v6 v7 + (b*(7202305843200*b^2*c + 569801288160*b^2 + 7202305843200*c^3 - 4878096721440*c^2 - 1986341333744*c + 136163066715)) * row6 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(-1200384307200*b^4 - 923372544000*b^2*c^2 + 1389636575360*b^2*c + 509474061824*b^2 + 277011763200*c^4 + 35356844160*c^3 - 302411130304*c^2 - 9251343220*c + 34692537075)) * row7 c b v0 v1 v2 v3 v4 v5 v6 v7 + (b*(-1662070579200*b^2*c + 1511875903200*b^2 - 1662070579200*c^3 + 4189656280800*c^2 - 262191601776*c - 528801874237)) * row8 c b v0 v1 v2 v3 v4 v5 v6 v7 + (1800576460800*b^4 + 4709199974400*b^2*c^2 - 2341159984320*b^2*c - 1413153559376*b^2 + 2908623513600*c^4 - 1048438422720*c^3 - 3111249862512*c^2 + 1381827298098*c + 173462685375) * row9 c b v0 v1 v2 v3 v4 v5 v6 v7 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9
    grind only
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9] at eqn
  grind only

private theorem lin1178 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h0 : row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h1 : row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h2 : row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h3 : row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h4 : row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h5 : row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h6 : row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h7 : row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h8 : row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h9 : row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) : 5871*v1 - 175*v3 = 0 := by
  have eqn : 30730815 * (5871*v1 - 175*v3) = (6*b*(-6246378432000*b^4 - 10113184128000*b^2*c^2 + 2148332814672*b^2*c + 312020208300*b^2 - 3866805696000*c^4 - 3007408113328*c^3 - 193891037724*c^2 - 20132098360*c - 20046734985)) * row0 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(7138718208000*b^4*c - 872355001512*b^4 + 7138718208000*b^2*c^3 + 3506833464608*b^2*c^2 + 1165854475372*b^2*c + 143246572320*b^2 + 16638450120*c^4 + 6263036980*c^3 - 2676995440*c^2 + 1075578525*c)) * row1 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(-5354038656000*b^4 + 17846795520000*b^2*c^2 + 1249722057120*b^2*c - 27942509952*b^2 + 23200834176000*c^4 - 1129850678880*c^3 - 14029869036848*c^2 - 731809209642*c - 45143567235)) * row2 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(-30934445568000*b^4*c - 7667770485480*b^4 - 30934445568000*b^2*c^3 - 89196851168*b^2*c^2 + 25519292759660*b^2*c + 1181285644836*b^2 + 43259970312*c^4 + 5931082740*c^3 - 10507986892*c^2 + 4613036785*c - 717052350)) * row3 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(29447212608000*b^4 - 5354038656000*b^2*c^2 + 21990003009744*b^2*c - 19962613625028*b^2 - 34801251264000*c^4 + 42216371265744*c^3 + 25819386862836*c^2 - 18095876350996*c - 861162789639)) * row4 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(-42832309248000*b^4*c + 20483845299024*b^4 - 42832309248000*b^2*c^3 + 49905118223552*b^2*c^2 - 5296420687040*b^2*c - 1222553769540*b^2 + 73209180528*c^4 - 129583555088*c^3 + 80624000420*c^2 - 64801045230*c + 60140204955)) * row5 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(17400625632000*b^4 - 11600417088000*b^2*c^2 - 30826212515688*b^2*c - 3802367869254*b^2 - 29001042720000*c^4 + 4272485340312*c^3 + 19851347580334*c^2 + 1034914817649*c + 116930751075)) * row6 c b v0 v1 v2 v3 v4 v5 v6 v7 + (3*(19036581888000*b^4*c + 11428765725984*b^4 + 19036581888000*b^2*c^3 - 6034745098112*b^2*c^2 - 16157337535016*b^2*c - 603636824196*b^2 - 13310760096*c^4 - 9077606280*c^3 + 1309035836*c^2 + 95606980*c - 358526175)) * row7 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(6692548320000*b^4 + 24093173952000*b^2*c^2 - 3936147857448*b^2*c - 8405777450166*b^2 + 17400625632000*c^4 - 21188050193448*c^3 - 12920899098786*c^2 + 9073509042089*c + 423773860020)) * row8 c b v0 v1 v2 v3 v4 v5 v6 v7 + (14277436416000*b^4*c - 3906775244976*b^4 + 14277436416000*b^2*c^3 + 12610470926016*b^2*c^2 - 14150976716176*b^2*c + 1758934465476*b^2 - 139762981008*c^4 - 27097220448*c^3 + 48482039628*c^2 - 8831745582*c - 1792630875) * row9 c b v0 v1 v2 v3 v4 v5 v6 v7 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9
    grind only
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9] at eqn
  grind only

private theorem lin1473 (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h0 : row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h1 : row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h2 : row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h3 : row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h4 : row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h5 : row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h6 : row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h7 : row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h8 : row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) (h9 : row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0) : v1 = 0 := by
  have eqn : 860462820 * (v1) = (24*b*(-7175039004*b^4 - 11611966008*b^2*c^2 + 2457254070*b^2*c + 358526175*b^2 - 4436927004*c^4 - 3475321930*c^3 - 220196905*c^2 - 23901745*c - 23901745)) * row0 c b v0 v1 v2 v3 v4 v5 v6 v7 + (12*(8223268140*b^4*c - 991049178*b^4 + 8232200280*b^2*c^3 + 4044702182*b^2*c^2 + 1329320541*b^2*c + 167312215*b^2 + 8932140*c^5 + 15879360*c^4 - 909755*c^3)) * row1 c b v0 v1 v2 v3 v4 v5 v6 v7 + (2*b*(-24600133728*b^4 + 82229108544*b^2*c^2 + 5766930384*b^2*c - 146842668*b^2 + 106829242272*c^4 - 5185517616*c^3 - 64601428076*c^2 - 3344983280*c - 215115705)) * row2 c b v0 v1 v2 v3 v4 v5 v6 v7 + (12*(-35572232436*b^4*c - 8826086106*b^4 - 35549008872*b^2*c^3 - 119669546*b^2*c^2 + 29344079043*b^2*c + 1360934666*b^2 + 23223564*c^5 + 35728560*c^4 - 12058389*c^3 + 909755*c^2)) * row3 c b v0 v1 v2 v3 v4 v5 v6 v7 + (4*b*(67650367752*b^4 - 12557312496*b^2*c^2 + 50680457196*b^2*c - 45784563702*b^2 - 80207680248*c^4 + 97228361196*c^3 + 59563224186*c^2 - 41717794274*c - 1957555145)) * row4 c b v0 v1 v2 v3 v4 v5 v6 v7 + (12*(-49246714584*b^4*c + 23507215368*b^4 - 49207413168*b^2*c^3 + 57262773452*b^2*c^2 - 6024302046*b^2*c - 1410202955*b^2 + 39301416*c^5 - 14489916*c^4 - 72614990*c^3 + 71705235*c^2 - 71705235*c + 71705235)) * row5 c b v0 v1 v2 v3 v4 v5 v6 v7 + (b*(159900869232*b^4 - 107343733536*b^2*c^2 - 283501141368*b^2*c - 35019429984*b^2 - 267244602768*c^4 + 39596074632*c^3 + 182679142976*c^2 + 9551146220*c + 1075578525)) * row6 c b v0 v1 v2 v3 v4 v5 v6 v7 + (12*(21897750288*b^4*c + 13142568612*b^4 + 21890604576*b^2*c^3 - 6951806288*b^2*c^2 - 18583316104*b^2*c - 695338217*b^2 - 7145712*c^5 - 14886900*c^4 - 2778888*c^3 + 909755*c^2)) * row7 c b v0 v1 v2 v3 v4 v5 v6 v7 + (b*(61500334320*b^4 + 221572700640*b^2*c^2 - 36175009080*b^2*c - 77337038832*b^2 + 160072366320*c^4 - 194985505080*c^3 - 118923391056*c^2 + 83467148776*c + 3906922495)) * row8 c b v0 v1 v2 v3 v4 v5 v6 v7 + (4*(16353642024*b^4*c - 4509603600*b^4 + 16278612048*b^2*c^3 + 14537489724*b^2*c^2 - 16197213430*b^2*c + 2026531115*b^2 - 75029976*c^5 - 119690676*c^4 + 40790106*c^3 + 13249341*c^2 - 2729265*c)) * row9 c b v0 v1 v2 v3 v4 v5 v6 v7 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9
    grind only
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9] at eqn
  grind only

def TraceChartLaw : Prop := ∀ c b v0 v1 v2 v3 v4 v5 v6 v7 : F, row0 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row1 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row2 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row3 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row4 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row5 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row6 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row7 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row8 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → row9 c b v0 v1 v2 v3 v4 v5 v6 v7 = 0 → (b = 0 ∧ (c = 0 ∨ c = 1)) ∨ (v0 = 0 ∧ v1 = 0 ∧ v2 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v5 = 0 ∧ v6 = 0 ∧ v7 = 0)

theorem traceChart : TraceChartLaw (F := F) := by
  intro c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have l399 := lin399 c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have l449 := lin449 c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have l774 := lin774 c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have l849 := lin849 c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have l1178 := lin1178 c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have l1473 := lin1473 c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
  have basics : v1 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v6 = 0 ∧ v2 = 2*v0 ∧ 2*v5 = v0 := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
    grind only
  obtain ⟨rfl,rfl,rfl,rfl,rfl,hv⟩ := basics
  have p0 : (1-c)*v0 = 0 := by unfold row0 at h0; grind only
  have p1 : b*v0 = 0 := by unfold row1 at h1; grind only
  by_cases hz : v0 = 0
  · subst v0
    have hz5 : v5 = 0 := by grind only
    subst v5
    by_cases hv7 : v7 = 0
    · right; grind only
    · left
      have p2 : c*v7 = 0 := by unfold row4 at h4; grind only
      have p3 : b*v7 = 0 := by unfold row9 at h9; grind only
      exact ⟨(by grind), Or.inl (by grind)⟩
  · left
    exact ⟨by grind, Or.inr (by grind)⟩

def cubeLaw : Prop := ∀ v0 v1 v2 v3 v4 v5 v6 v7 : F, 3*v0 = 0 → 10*v1 - 2*v4 = 0 → 7*v2 = 0 → 2*v6 = 0 → 0 = 0 → v1 = 0 → 6*v2 - 4*v5 = 0 → 5*v3 - 4*v6 = 0 → 0 = 0 → 0 = 0 → v7 = 0 → v0 = 0 ∧ v1 = 0 ∧ v2 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v5 = 0 ∧ v6 = 0 ∧ v7 = 0
theorem cubeTangent : cubeLaw (F := F) := by
  unfold cubeLaw
  intros
  grind only

def doubleRootLaw : Prop := ∀ v0 v1 v2 v3 v4 v5 v6 v7 : F, 0 = 0 → -6*v1 + 10*v4 = 0 → v0 - 4*v2 + 14*v5 = 0 → 6*v1 + 2*v3 - 4*v4 + 6*v6 = 0 → 5*v2 - 4*v5 + 2*v7 = 0 → 2*v1 = 0 → 2*v0 - 4*v2 + 12*v5 = 0 → 5*v1 - 6*v3 + 2*v4 + 16*v6 = 0 → 8*v2 + 4*v7 = 0 → 5*v3 - 2*v6 = 0 → v0 = 0 → v0 = 0 ∧ v1 = 0 ∧ v2 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v5 = 0 ∧ v6 = 0 ∧ v7 = 0
theorem doubleRootTangent : doubleRootLaw (F := F) := by
  unfold doubleRootLaw
  intros
  grind only

def harmonicLaw : Prop := ∀ v0 v1 v2 v3 v4 v5 v6 v7 : F, 3*v0 = 0 → 16*v1 - 12*v4 = 0 → -v0 + 11*v2 - 14*v5 = 0 → -6*v1 - 2*v3 + 4*v4 - 4*v6 = 0 → -5*v2 + 4*v5 - 2*v7 = 0 → -v1 = 0 → -2*v0 + 10*v2 - 16*v5 = 0 → -5*v1 + 11*v3 - 2*v4 - 20*v6 = 0 → -8*v2 - 4*v7 = 0 → -5*v3 + 2*v6 = 0 → v0 = 0 ∧ v1 = 0 ∧ v2 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v5 = 0 ∧ v6 = 0 ∧ v7 = 0
theorem harmonicTangent : harmonicLaw (F := F) := by
  unfold harmonicLaw
  intros
  grind only

-- X acts by congruence on inverse metrics. Clearing denominators keeps
-- these identities valid over every characteristic-zero field.
structure Mat (F : Type) where
  a : F
  b : F
  c : F
  d : F

def mul (m n : Mat F) : Mat F :=
  ⟨m.a*n.a+m.b*n.c,m.a*n.b+m.b*n.d,m.c*n.a+m.d*n.c,m.c*n.b+m.d*n.d⟩
def adj (m : Mat F) : Mat F := ⟨m.d,-m.b,-m.c,m.a⟩
def det (m : Mat F) : F := m.a*m.d-m.b*m.c
def scale (k : F) (m : Mat F) : Mat F := ⟨k*m.a,k*m.b,k*m.c,k*m.d⟩
def plus (m n : Mat F) : Mat F := ⟨m.a+n.a,m.b+n.b,m.c+n.c,m.d+n.d⟩
def sand (x a : Mat F) := mul (mul x a) x
omit [Lean.Grind.IsCharP F 0] in
private theorem reflected (x a : Mat F) :
    sand x (adj (sand x (adj a))) = scale (det x * det x) a := by
  cases x; cases a; unfold sand mul adj scale det; congr 1 <;> grind only
omit [Lean.Grind.IsCharP F 0] in
private theorem distribute (x a b : Mat F) (u v : F) :
    sand x (plus (scale u a) (scale v b)) =
      plus (scale u (sand x a)) (scale v (sand x b)) := by
  cases x; cases a; cases b; unfold sand mul scale plus; congr 1 <;> grind only

def SpdLaw : Prop := ∀ x a b : Mat F,
  det a ≠ 0 → det x * det x = det a * det b →
  sand x (adj a) = scale (det a) b →
  sand x (plus (scale (det b) (adj a)) (scale (det a) (adj b))) =
    scale (det a * det b) (plus a b)

theorem spdInvariance : SpdLaw (F := F) := by
  intro x a b ha hd hab
  have rev := reflected x a
  rw [hab, hd] at rev
  rw [distribute, hab]
  cases a; cases b; cases x
  unfold scale plus sand adj mul det at *
  injection rev with r1 r2 r3 r4
  congr 1 <;> grind only

def ScalarLaw : Prop := ∀ a b : F, a+b ≠ 0 → ((a+b)/2)*(2*a*b/(a+b)) = a*b
theorem scalarInvariance : ScalarLaw (F := F) := by
  unfold ScalarLaw
  intros
  grind

def chartCertificate : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], TraceChartLaw (F := L)
theorem chartChecked : chartCertificate := by intro L _ _; exact traceChart

def pureCertificate : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], cubeLaw (F := L)
theorem pureChecked : pureCertificate := by intro L _ _; exact cubeTangent

def mixedCertificate : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], doubleRootLaw (F := L)
theorem mixedChecked : mixedCertificate := by intro L _ _; exact doubleRootTangent

def traceFreeCertificate : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], harmonicLaw (F := L)
theorem traceFreeChecked : traceFreeCertificate := by intro L _ _; exact harmonicTangent

def matrixCertificate : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], SpdLaw (F := L)
theorem matrixChecked : matrixCertificate := by intro L _ _; exact spdInvariance

def commutingCertificate : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], ScalarLaw (F := L)
theorem commutingChecked : commutingCertificate := by intro L _ _; exact scalarInvariance

def cubeProlongation : Prop := ∀ v0 v1 v2 v3 v4 v5 v6 v7 : F, 3*v0 = 0 → 10*v1 - 2*v4 = 0 → 7*v2 = 0 → 2*v6 = 0 → 0 = 0 → v1 = 0 → 6*v2 - 4*v5 = 0 → 5*v3 - 4*v6 = 0 → 0 = 0 → 0 = 0 → 5*v3*v6 - 2*v6^2 + 3*v7^2 = 0 → v0 = 0 ∧ v1 = 0 ∧ v2 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v5 = 0 ∧ v6 = 0 ∧ v7 = 0
theorem cubeProlong : cubeProlongation (F := F) := by
  intro v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10
  have ker : 1*v0 = (0)*v7 ∧ 1*v1 = (0)*v7 ∧ 1*v2 = (0)*v7 ∧ 1*v3 = (0)*v7 ∧ 1*v4 = (0)*v7 ∧ 1*v5 = (0)*v7 ∧ 1*v6 = (0)*v7 := by clear h10; grind only
  obtain ⟨k0,k1,k2,k3,k4,k5,k6⟩ := ker
  have hz : v7*v7 = 0 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9; grind only
  grind
def cubeJetLaw : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], cubeProlongation (F := L)
theorem cubeJetChecked : cubeJetLaw := by intro L _ _; exact cubeProlong

def doubleRootProlongation : Prop := ∀ v0 v1 v2 v3 v4 v5 v6 v7 : F, 0 = 0 → -6*v1 + 10*v4 = 0 → v0 - 4*v2 + 14*v5 = 0 → 6*v1 + 2*v3 - 4*v4 + 6*v6 = 0 → 5*v2 - 4*v5 + 2*v7 = 0 → 2*v1 = 0 → 2*v0 - 4*v2 + 12*v5 = 0 → 5*v1 - 6*v3 + 2*v4 + 16*v6 = 0 → 8*v2 + 4*v7 = 0 → 5*v3 - 2*v6 = 0 → 3*v0^2 - 2*v1^2 + 5*v1*v4 = 0 → v0 = 0 ∧ v1 = 0 ∧ v2 = 0 ∧ v3 = 0 ∧ v4 = 0 ∧ v5 = 0 ∧ v6 = 0 ∧ v7 = 0
theorem doubleRootProlong : doubleRootProlongation (F := F) := by
  intro v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10
  have ker : 4*v0 = (-1)*v7 ∧ 1*v1 = (0)*v7 ∧ 2*v2 = (-1)*v7 ∧ 1*v3 = (0)*v7 ∧ 1*v4 = (0)*v7 ∧ 8*v5 = (-1)*v7 ∧ 1*v6 = (0)*v7 := by clear h10; grind only
  obtain ⟨k0,k1,k2,k3,k4,k5,k6⟩ := ker
  have hz : v7*v7 = 0 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9; grind only
  grind
def doubleRootJetLaw : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], doubleRootProlongation (F := L)
theorem doubleRootJetChecked : doubleRootJetLaw := by intro L _ _; exact doubleRootProlong

def support1 : Prop := ∀ w0 : F, 3*w0 = 0 → w0 = 0
theorem diag1 : support1 (F := F) := by unfold support1; intros; grind only

def support2 : Prop := ∀ w0 w1 w2 w3 w4 w5 : F, 10*w0 - 2*w3 = 0 → -4*w0 + 7*w1 + 5*w3 = 0 → -4*w1 + 6*w4 + 2*w5 = 0 → w5 = 0 → w0 = 0 → 2*w0 + 6*w1 - 4*w4 = 0 → 5*w2 + 7*w4 - 4*w5 = 0 → -2*w2 + 10*w5 = 0 → w0 = 0 ∧ w1 = 0 ∧ w2 = 0 ∧ w3 = 0 ∧ w4 = 0 ∧ w5 = 0
theorem diag2 : support2 (F := F) := by unfold support2; intros; grind only

def support3 : Prop := ∀ w0 w1 w2 w3 w4 w5 w6 w7 w8 : F, 14*w0 = 0 → -4*w0 + 10*w3 + 4*w4 - 4*w6 + 2*w7 = 0 → -4*w0 - 4*w3 + 2*w5 + 10*w6 + 4*w8 = 0 → 6*w4 - 4*w7 = 0 → -4*w4 + 5*w5 + 5*w7 - 4*w8 = 0 → -4*w5 + 6*w8 = 0 → 6*w0 - 4*w6 = 0 → 4*w0 + 10*w1 - 4*w4 + 2*w6 - 4*w7 = 0 → -4*w0 + 5*w2 + 5*w6 - 4*w8 = 0 → 14*w4 = 0 → -4*w1 + 2*w2 - 4*w4 + 10*w7 + 4*w8 = 0 → -4*w2 + 6*w8 = 0 → 6*w0 - 4*w3 = 0 → -4*w0 + 5*w1 + 5*w3 - 4*w4 = 0 → 4*w0 + 10*w2 + 2*w3 - 4*w5 - 4*w8 = 0 → -4*w1 + 6*w4 = 0 → 2*w1 - 4*w2 + 4*w4 + 10*w5 - 4*w8 = 0 → 14*w8 = 0 → w0 = 0 ∧ w1 = 0 ∧ w2 = 0 ∧ w3 = 0 ∧ w4 = 0 ∧ w5 = 0 ∧ w6 = 0 ∧ w7 = 0 ∧ w8 = 0
theorem diag3 : support3 (F := F) := by unfold support3; intros; grind only

def support4 : Prop := ∀ w0 w1 w2 w3 : F, 4*w1 + 4*w2 + 4*w3 = 0 → 10*w1 - 4*w2 - 4*w3 = 0 → -4*w1 + 10*w2 - 4*w3 = 0 → -4*w1 - 4*w2 + 10*w3 = 0 → 10*w0 - 4*w2 - 4*w3 = 0 → 4*w0 + 4*w2 + 4*w3 = 0 → -4*w0 + 10*w2 - 4*w3 = 0 → -4*w0 - 4*w2 + 10*w3 = 0 → 10*w0 - 4*w1 - 4*w3 = 0 → -4*w0 + 10*w1 - 4*w3 = 0 → 4*w0 + 4*w1 + 4*w3 = 0 → -4*w0 - 4*w1 + 10*w3 = 0 → 10*w0 - 4*w1 - 4*w2 = 0 → -4*w0 + 10*w1 - 4*w2 = 0 → -4*w0 - 4*w1 + 10*w2 = 0 → 4*w0 + 4*w1 + 4*w2 = 0 → w0 = 0 ∧ w1 = 0 ∧ w2 = 0 ∧ w3 = 0
theorem diag4 : support4 (F := F) := by unfold support4; intros; grind only

def DiagonalLaw : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], support1 (F := L) ∧ support2 (F := L) ∧ support3 (F := L) ∧ support4 (F := L)
theorem diagonalChecked : DiagonalLaw := by intro L _ _; exact ⟨diag1,diag2,diag3,diag4⟩

-- Euclidean contractions in the fixed orthonormal frame. Cubic entries
-- are tensor components, so the two off-diagonal monomials have weight 3.
structure Cub (F : Type) where
  a : F
  b : F
  c : F
  d : F
def prodK (k : Cub F) (u v : F × F) : F × F :=
  (k.a*u.1*v.1+k.b*(u.1*v.2+u.2*v.1)+k.c*u.2*v.2,
   k.b*u.1*v.1+k.c*(u.1*v.2+u.2*v.1)+k.d*u.2*v.2)
def deriv (p q : Cub F) (u : F × F) : Cub F :=
  ⟨u.1*p.a+u.2*q.a,u.1*p.b+u.2*q.b,u.1*p.c+u.2*q.c,u.1*p.d+u.2*q.d⟩
def obstruction (k p q : Cub F) (h : F × F) : F × F :=
  let a := prodK k h h
  let dh := deriv p q h
  let t := prodK k h (prodK dh h h)
  let u := prodK (deriv p q a) h h
  let v := prodK dh h a
  (2*t.1+5*u.1-4*v.1,2*t.2+5*u.2-4*v.2)
def flatQ (k p q : Cub F) := ∀ x y : F, obstruction k p q (x,y) = (0,0)
-- The directional derivative of the quartic. r,s are two slices of
-- the Hessian. Even independent slices suffice for the planar result.
def prolongQ (k p q along r s : Cub F) := ∀ x y : F,
  let e := obstruction along p q (x,y)
  let f := obstruction k r s (x,y)
  e.1+f.1 = 0 ∧ e.2+f.2 = 0
def quart (a b c d e x y : F) := a*x^4+b*x^3*y+c*x^2*y^2+d*x*y^3+e*y^4
private theorem coeffs (a b c d e : F) (h : ∀ x y, quart a b c d e x y = 0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 := by
  have h0 := h 1 0
  have h1 := h 1 1
  have h2 := h 1 (-1)
  have h3 := h 1 2
  have h4 := h 0 1
  unfold quart at *
  grind only
private theorem chartRows (c b v0 v1 v2 v3 v4 v5 v6 v7 : F) (h : flatQ (⟨1-c,b,c,-b⟩ : Cub F) (⟨v0,v1,v2,v3⟩ : Cub F) (⟨v4,v5,v6,v7⟩ : Cub F)) : (row0 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row1 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row2 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row3 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row4 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row5 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row6 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row7 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row8 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 ∧ (row9 c b v0 v1 v2 v3 v4 v5 v6 v7)=0 := by
  have f0 : ∀ x y, quart (row0 c b v0 v1 v2 v3 v4 v5 v6 v7) (row1 c b v0 v1 v2 v3 v4 v5 v6 v7) (row2 c b v0 v1 v2 v3 v4 v5 v6 v7) (row3 c b v0 v1 v2 v3 v4 v5 v6 v7) (row4 c b v0 v1 v2 v3 v4 v5 v6 v7) x y = 0 := by
    intro x y
    have hx := congrArg Prod.fst (h x y)
    dsimp [obstruction, deriv, prodK] at hx
    unfold quart row0 row1 row2 row3 row4
    grind only
  have f1 : ∀ x y, quart (row5 c b v0 v1 v2 v3 v4 v5 v6 v7) (row6 c b v0 v1 v2 v3 v4 v5 v6 v7) (row7 c b v0 v1 v2 v3 v4 v5 v6 v7) (row8 c b v0 v1 v2 v3 v4 v5 v6 v7) (row9 c b v0 v1 v2 v3 v4 v5 v6 v7) x y = 0 := by
    intro x y
    have hx := congrArg Prod.snd (h x y)
    dsimp [obstruction, deriv, prodK] at hx
    unfold quart row5 row6 row7 row8 row9
    grind only
  obtain ⟨a,b₁,c₁,d,e⟩ := coeffs _ _ _ _ _ f0
  obtain ⟨f,g,h₁,i,j⟩ := coeffs _ _ _ _ _ f1
  exact ⟨a,b₁,c₁,d,e,f,g,h₁,i,j⟩
private theorem harmRows (v0 v1 v2 v3 v4 v5 v6 v7 : F) (h : flatQ (⟨1,0,-1,0⟩ : Cub F) (⟨v0,v1,v2,v3⟩ : Cub F) (⟨v4,v5,v6,v7⟩ : Cub F)) : (3*v0)=0 ∧ (16*v1 - 12*v4)=0 ∧ (-v0 + 11*v2 - 14*v5)=0 ∧ (-6*v1 - 2*v3 + 4*v4 - 4*v6)=0 ∧ (-5*v2 + 4*v5 - 2*v7)=0 ∧ (-v1)=0 ∧ (-2*v0 + 10*v2 - 16*v5)=0 ∧ (-5*v1 + 11*v3 - 2*v4 - 20*v6)=0 ∧ (-8*v2 - 4*v7)=0 ∧ (-5*v3 + 2*v6)=0 := by
  have f0 : ∀ x y, quart (3*v0) (16*v1 - 12*v4) (-v0 + 11*v2 - 14*v5) (-6*v1 - 2*v3 + 4*v4 - 4*v6) (-5*v2 + 4*v5 - 2*v7) x y = 0 := by
    intro x y
    have hx := congrArg Prod.fst (h x y)
    dsimp [obstruction, deriv, prodK] at hx
    unfold quart
    grind only
  have f1 : ∀ x y, quart (-v1) (-2*v0 + 10*v2 - 16*v5) (-5*v1 + 11*v3 - 2*v4 - 20*v6) (-8*v2 - 4*v7) (-5*v3 + 2*v6) x y = 0 := by
    intro x y
    have hx := congrArg Prod.snd (h x y)
    dsimp [obstruction, deriv, prodK] at hx
    unfold quart
    grind only
  obtain ⟨a,b₁,c₁,d,e⟩ := coeffs _ _ _ _ _ f0
  obtain ⟨f,g,h₁,i,j⟩ := coeffs _ _ _ _ _ f1
  exact ⟨a,b₁,c₁,d,e,f,g,h₁,i,j⟩

def BinaryJetRigidity : Prop := ∀ (k p q r s u v : Cub F),
  ((∃ c b : F, k = (⟨1-c,b,c,-b⟩ : Cub F)) ∨ k = (⟨1,0,-1,0⟩ : Cub F)) →
  flatQ k p q → prolongQ k p q p r s → prolongQ k p q q u v →
  p = (⟨0,0,0,0⟩ : Cub F) ∧ q = (⟨0,0,0,0⟩ : Cub F)
theorem binaryRigidity : BinaryJetRigidity (F := F) := by
  intro k p q r s u v normal flat dx dy
  obtain ⟨v0,v1,v2,v3⟩ := p
  obtain ⟨v4,v5,v6,v7⟩ := q
  suffices hz : v0=0 ∧ v1=0 ∧ v2=0 ∧ v3=0 ∧ v4=0 ∧ v5=0 ∧ v6=0 ∧ v7=0 by
    obtain ⟨rfl,rfl,rfl,rfl,rfl,rfl,rfl,rfl⟩ := hz
    exact ⟨rfl,rfl⟩
  rcases normal with ⟨c,b,rfl⟩ | rfl
  · obtain ⟨h0,h1,h2,h3,h4,h5,h6,h7,h8,h9⟩ := chartRows c b v0 v1 v2 v3 v4 v5 v6 v7 flat
    rcases traceChart c b v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 with ⟨rfl, hc⟩ | hz
    · rcases hc with rfl | rfl
      have hp := (dy 0 1).2
      dsimp [obstruction, prodK, deriv] at hp
      unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9 at *
      apply cubeProlong v0 v1 v2 v3 v4 v5 v6 v7 <;> grind only
      have hp := (dx 1 0).1
      dsimp [obstruction, prodK, deriv] at hp
      unfold row0 row1 row2 row3 row4 row5 row6 row7 row8 row9 at *
      apply doubleRootProlong v0 v1 v2 v3 v4 v5 v6 v7 <;> grind only
    · exact hz
  · obtain ⟨h0,h1,h2,h3,h4,h5,h6,h7,h8,h9⟩ := harmRows v0 v1 v2 v3 v4 v5 v6 v7 flat
    exact harmonicTangent v0 v1 v2 v3 v4 v5 v6 v7 h0 h1 h2 h3 h4 h5 h6 h7 h8 h9
def BinaryLaw : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], BinaryJetRigidity (F := L)
theorem binaryChecked : BinaryLaw := by intro L _ _; exact binaryRigidity

-- Ordinary polynomial coefficients in ascending powers of time, on [-1,1].
abbrev TimePoly := List Rat
private def pmul (a b : TimePoly) : TimePoly :=
  (List.range (a.length+b.length-1)).map fun k =>
    ((List.range (k+1)).map fun i => a[i]?.getD 0 * b[k-i]?.getD 0).sum
private def pdiff (a : TimePoly) : TimePoly :=
  (List.range (a.length-1)).map fun i => (i+1 : Nat) * a[i+1]?.getD 0
private def pint (a : TimePoly) : TimePoly :=
  0 :: (a.zipIdx.map fun (v,i) => v / (i+1 : Nat))
private def dirichlet (a : TimePoly) : TimePoly :=
  let q := pint (pint a)
  let right := q.sum
  let left := (q.zipIdx.map fun (v,i) => if i%2=0 then v else -v).sum
  (-(right+left)/2) :: ((left-right)/2) :: q.drop 2
-- The two velocity children are unordered; factorials remove repetitions
-- among the symmetric spatial derivatives in the Taylor expansion.
structure TreeStep where
  spatial : List Nat
  left : Nat
  right : Nat
private def grow (table : Array TimePoly) (node : TreeStep) : Array TimePoly :=
  let atIdx := fun i : Nat => table[i]?.getD []
  let mult : Rat := if node.left=node.right then 1 else 2
  let denominator : Nat := ((node.spatial.eraseDups.map fun i =>
    (List.range (node.spatial.count i)).foldl (fun acc j => acc*(j+1)) 1)).prod
  let args := node.spatial.foldl (fun acc i => pmul acc (atIdx i)) [1]
  let velocities := pmul (pdiff (atIdx node.left)) (pdiff (atIdx node.right))
  table.push (dirichlet ((pmul args velocities).map fun x => -mult*x/(denominator : Rat)))
private def jetNodes : List TreeStep := [
  ⟨[],0,0⟩, ⟨[],1,0⟩, ⟨[0],0,0⟩, ⟨[1],0,0⟩,
  ⟨[],2,0⟩, ⟨[],1,1⟩, ⟨[],3,0⟩, ⟨[0,0],0,0⟩,
  ⟨[0],1,0⟩, ⟨[2],0,0⟩, ⟨[1,0],0,0⟩, ⟨[1],1,0⟩,
  ⟨[3],0,0⟩, ⟨[],4,0⟩, ⟨[],5,0⟩, ⟨[],6,0⟩,
  ⟨[],2,1⟩, ⟨[],7,0⟩, ⟨[],1,3⟩, ⟨[],8,0⟩,
  ⟨[],9,0⟩, ⟨[0,0,0],0,0⟩, ⟨[0,0],1,0⟩, ⟨[0],2,0⟩,
  ⟨[0],1,1⟩, ⟨[0],3,0⟩, ⟨[4],0,0⟩, ⟨[5],0,0⟩,
  ⟨[6],0,0⟩, ⟨[2,0],0,0⟩, ⟨[2],1,0⟩, ⟨[7],0,0⟩,
  ⟨[1,1],0,0⟩, ⟨[1,0,0],0,0⟩, ⟨[1,0],1,0⟩, ⟨[1],2,0⟩,
  ⟨[1],1,1⟩, ⟨[1],3,0⟩, ⟨[8],0,0⟩, ⟨[9],0,0⟩,
  ⟨[3,0],0,0⟩, ⟨[3],1,0⟩, ⟨[],10,0⟩, ⟨[],11,0⟩,
  ⟨[],12,0⟩, ⟨[],4,1⟩, ⟨[],13,0⟩, ⟨[],14,0⟩,
  ⟨[],15,0⟩, ⟨[],16,0⟩, ⟨[],17,0⟩, ⟨[],5,1⟩,
  ⟨[],18,0⟩, ⟨[],6,1⟩, ⟨[],19,0⟩, ⟨[],2,2⟩,
  ⟨[],2,3⟩, ⟨[],20,0⟩, ⟨[],21,0⟩, ⟨[],7,1⟩,
  ⟨[],1,8⟩, ⟨[],1,9⟩, ⟨[],22,0⟩, ⟨[],23,0⟩,
  ⟨[],24,0⟩, ⟨[],25,0⟩, ⟨[],26,0⟩, ⟨[],3,3⟩,
  ⟨[0,0,0,0],0,0⟩, ⟨[0,0,0],1,0⟩, ⟨[0,0],2,0⟩, ⟨[0,0],1,1⟩,
  ⟨[0,0],3,0⟩, ⟨[0],4,0⟩, ⟨[0],5,0⟩, ⟨[0],6,0⟩,
  ⟨[0],2,1⟩, ⟨[0],7,0⟩, ⟨[0],1,3⟩, ⟨[0],8,0⟩,
  ⟨[0],9,0⟩]
private def dualWeights : List Rat :=
  let table := jetNodes.foldl grow #[[0,1]]
  [4, 7, 9, 28, 29, 31, 34, 36, 37, 39, 41, 43, 45, 46, 48, 53, 55, 57, 59, 60, 62, 63, 65, 66, 70, 73, 75, 76, 77, 80].map (fun (i : Nat) => 2*((table[i]?.getD [])[0]?.getD 0))
def GreenWeightsLaw : Prop := dualWeights = [5/12, 1/6, -1/3, -11/90, 7/90, 1/15, 1/40, -8/45, 1/20, 7/180, 1/60, -1/30, -1/10, 13/90, -13/90, -1/15, 1/90, -1/15, 4/45, 1/15, -4/45, 1/90, 1/45, 1/15, -1/45, -1/180, 2/15, -2/45, -1/45, -1/45]
set_option maxRecDepth 100000 in
theorem greenChecked : GreenWeightsLaw := by unfold GreenWeightsLaw; decide +kernel

-- Cleared 2 by 2 geometric mean construction. t is the positive root
-- of det B / det A, and the numerator of X is B+tA.
def adjTrace (a b : Mat F) : F := (mul (adj a) b).a+(mul (adj a) b).d
def ExplicitSpdLaw : Prop := ∀ (a b : Mat F) (t : F),
  t*t*det a = det b →
  sand (plus b (scale t a)) (adj a) =
    scale (adjTrace a b + 2*t*det a) b
theorem explicitSpd : ExplicitSpdLaw (F := F) := by
  intro a b t h
  cases a; cases b
  unfold sand det adjTrace adj scale plus mul at *
  congr 1 <;> grind only
def GeometricLaw : Prop := ∀ (L : Type) [Lean.Grind.Field L] [Lean.Grind.IsCharP L 0], ExplicitSpdLaw (F := L)
theorem geometricChecked : GeometricLaw := by intro L _ _; exact explicitSpd
theorem rationalProduct (a b : Rat) (h : a+b ≠ 0) :
    ((a+b)/2)*(2*a*b/(a+b)) = a*b := scalarInvariance a b h

-- Pivot columns of the exact sixth-order maps, evaluated in seven directions.
-- Multiplication by the listed rational inverse is a literal identity test.
private def inverseCheck (a v : List (List Rat)) : Bool :=
  (List.range 14).all fun i => (List.range 14).all fun j =>
    let row := a[i]?.getD []
    let col := v[j]?.getD []
    (row.zipWith (· * ·) col).sum == (if i=j then 1 else 0)
-- Zero-based columns: [1, 2, 3, 4, 5, 6, 7, 10, 11, 12, 13, 14, 16, 17]
private def cubePivot : List (List Rat) := [
  [0, 0, 0, 0, 0, 0, 0, 0, 0, 1/72, 0, 0, 0, 0],
  [0, 0, 0, 0, 0, 0, 0, 1/90, 0, 0, 0, 0, 0, 0],
  [-1/180, -1/180, 0, 1/60, 1/45, 1/180, 0, 1/90, 0, 1/72, 1/20, 13/360, 1/60, 1/10],
  [1/180, -1/180, 0, -1/60, 1/45, -1/180, 0, 1/90, 0, 1/72, -1/20, 13/360, -1/60, 1/10],
  [-2/45, -4/45, 0, 2/15, 16/45, 8/45, 0, 32/45, 0, 1/72, 1/10, 13/90, 1/30, 2/5],
  [2/45, -4/45, 0, -2/15, 16/45, -8/45, 0, 32/45, 0, 1/72, -1/10, 13/90, -1/30, 2/5],
  [-2/45, -1/45, 0, 2/15, 4/45, 1/90, 0, 1/90, 0, 8/9, 8/5, 26/45, 8/15, 8/5],
  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1/360, 0, 0, 0],
  [0, 0, 0, 0, 0, 0, 0, 0, 1/36, 0, 0, 0, 0, 0],
  [1/60, 1/36, 1/90, 0, 1/20, 4/45, 7/180, 11/180, 1/36, 0, 1/360, 1/36, 0, -1/60],
  [1/60, -1/36, 1/90, 0, -1/20, 4/45, -7/180, -11/180, 1/36, 0, 1/360, -1/36, 0, 1/60],
  [1/15, 2/9, 8/45, 0, 2/5, 64/45, 56/45, 88/45, 16/9, 0, 1/360, 1/18, 0, -1/30],
  [1/15, -2/9, 8/45, 0, -2/5, 64/45, -56/45, -88/45, 16/9, 0, 1/360, -1/18, 0, 1/30],
  [4/15, 2/9, 2/45, 0, 2/5, 16/45, 7/90, 11/90, 1/36, 0, 8/45, 8/9, 0, -8/15]]
private def cubeInverseColumns : List (List Rat) := [
  [0, -405/29, 720, 150, 225/29, -90, 0, 0, 0, 72, 0, -450/73, -120, -750/73],
  [0, 8100/29, 720, 150, -4500/29, -90, -990/7, 90, 0, 0, 0, 1440/73, -120, 2400/73],
  [0, 270/29, 480, 90, -150/29, -60, 0, 0, 0, 0, 0, 240/73, -40, 400/73],
  [0, 270/29, -160, -70/3, -150/29, 20, 0, 0, 0, 0, 0, 240/73, -40/3, 400/73],
  [0, -135/58, -40, -10/3, 75/58, 5, 0, 0, 0, 0, 0, -15/73, 5/3, -25/73],
  [0, -135/58, 24, 0, 75/58, -3, 0, 0, 0, 0, 0, -15/73, 1, -25/73],
  [0, 0, -16, -10/3, 0, 2, 0, 0, 0, 0, 0, 0, 8/3, 0],
  [-75, 1800/29, 45/2, -25, 450/29, 0, -90/7, 0, 0, 0, 360, -4320/73, -1080, 1560/73],
  [240, 1800/29, -450, 80, 450/29, 0, -90/7, 0, 36, 0, 0, -4320/73, 0, 1560/73],
  [40, 1080/29, -15, 40/3, 270/29, 0, -60/7, 0, 0, 0, 0, -1440/73, 0, 520/73],
  [40, -280/29, -15, 40/3, -70/29, 0, 20/7, 0, 0, 0, 0, -480/73, 0, 520/219],
  [-5/2, -40/29, 15/4, -5/6, -10/29, 0, 5/7, 0, 0, 0, 0, 60/73, 0, -65/219],
  [-5/2, 0, 15/4, -5/6, 0, 0, -3/7, 0, 0, 0, 0, 36/73, 0, -13/73],
  [0, -40/29, 0, 0, -10/29, 0, 2/7, 0, 0, 0, 0, 96/73, 0, -104/219]]
-- Zero-based columns: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
private def mixedPivot : List (List Rat) := [
  [-1/18, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2/45, 0, 0, 0],
  [-23/90, -31/60, -41/180, 1/30, -71/180, -4/5, -61/180, 1/15, -5/36, -17/60, -1/9, 1/30, 1/360, -1/180],
  [-23/90, 31/60, -41/180, -1/30, 71/180, -4/5, 61/180, 1/15, -5/36, 17/60, -1/9, -1/30, 1/360, 1/180],
  [-77/90, -39/10, -191/45, 4/15, -161/90, -136/15, -94/9, 16/15, -7/45, -38/15, -176/45, 16/15, 1/90, 7/45],
  [-77/90, 39/10, -191/45, -4/15, 161/90, -136/15, 94/9, 16/15, -7/45, 38/15, -176/45, -16/15, 1/90, -7/45],
  [-304/45, -76/15, -14/45, 4/15, -388/45, -104/15, -7/9, 4/15, -118/45, -11/5, -14/45, 1/15, 2/45, -38/45],
  [0, 1/36, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1/90],
  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2/9, 0, 0],
  [-1/5, -11/36, -1/20, 1/18, -2/5, -89/180, 2/15, 41/180, -1/5, -17/90, 11/60, 31/180, 1/90, 13/360],
  [1/5, -11/36, 1/20, 1/18, -2/5, 89/180, 2/15, -41/180, 1/5, -17/90, -11/60, 31/180, -1/90, 13/360],
  [-2/5, -47/36, -29/30, 4/45, -8/5, -323/90, 8/3, 62/9, -8/5, -88/45, 46/5, 604/45, 1/45, 1/9],
  [2/5, -47/36, 29/30, 4/45, -8/5, 323/90, 8/3, -62/9, 8/5, -88/45, -46/5, 604/45, -1/45, 1/9],
  [-32/5, -32/9, 28/15, 46/45, -32/5, -244/45, 0, 5/9, -8/5, -82/45, -7/15, 1/45, 16/45, 10/9]]
private def mixedInverseColumns : List (List Rat) := [
  [-18, -21153/2572, -366093/10208, -241941/205760, 4614/643, 192393/10208, 299967/205760, 0, -152451/10208, 560157/205760, 0, 0, 26955/319, 105765/5144],
  [0, -21153/2572, 146432115/2715328, -241941/205760, 4614/643, -33257655/2715328, 299967/205760, 1305/38, 16499565/2715328, 560157/205760, -45/2, 0, -167715/319, 105765/5144],
  [0, -4520/643, 210645/35728, -233099/9002, 1000/643, -102705/35728, 7933/9002, 0, 70395/35728, 40003/9002, 0, 0, -21030/319, 11300/643],
  [0, 6509/1929, 210645/35728, 27407351/1080240, 3152/1929, -102705/35728, -252037/1080240, 0, 70395/35728, -3493327/1080240, 0, 0, -21030/319, -32545/3858],
  [0, 5053/15432, -4275/12992, 10252327/8641920, -112/1929, 1335/12992, -664949/8641920, 0, 195/12992, -2321279/8641920, 0, 0, 195/58, -25265/30864],
  [0, -3721/25720, -4275/12992, -16710859/14403200, -326/3215, 1335/12992, 641633/14403200, 0, 195/12992, 2997443/14403200, 0, 0, 195/58, 3721/10288],
  [0, 7051/38580, 0, 80647/3086400, -1538/9645, 0, -99989/3086400, 0, 0, -186719/3086400, 0, 0, 0, -7051/15432],
  [0, -26265/2572, -3632625/246848, -52486431/288064, -9750/643, 1698525/246848, -166083/288064, -45/19, -4190895/246848, 4816407/288064, 0, 0, -495/29, 594285/5144],
  [0, -39237/1286, -3632625/246848, -12233955/144032, -3828/643, 1698525/246848, -204447/144032, -45/19, -4190895/246848, 7873395/144032, 0, 9/2, -495/29, 196185/2572],
  [0, 1517/1286, -620685/61712, 12946103/720160, 148/643, 294345/61712, 7739/720160, -30/19, -660435/61712, -224431/720160, 0, 0, 1500/29, -7585/2572],
  [0, 1517/1286, 54265/15428, 12946103/720160, 148/643, -26405/15428, 7739/720160, 10/19, 48695/15428, -224431/720160, 0, 0, -1720/29, -7585/2572],
  [0, 1189/5144, 2001985/5430656, 182233/411520, 29/643, -898925/5430656, 6229/411520, 5/38, 2069855/5430656, -180641/411520, 0, 0, -985/638, -5945/10288],
  [0, 1189/5144, -226035/5430656, 182233/411520, 29/643, 68535/5430656, 6229/411520, -3/38, -20973/5430656, -180641/411520, 0, 0, 1227/638, -5945/10288],
  [0, 0, 80725/246848, 0, 0, -37745/246848, 0, 1/19, 93131/246848, 0, 0, 0, 11/29, 0]]
def SixthRankLaw : Prop := inverseCheck cubePivot cubeInverseColumns = true ∧ inverseCheck mixedPivot mixedInverseColumns = true
theorem sixthRankChecked : SixthRankLaw := by unfold SixthRankLaw; decide +kernel
end Astra951
