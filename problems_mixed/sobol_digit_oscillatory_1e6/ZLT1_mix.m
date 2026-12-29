function varargout = ZLT1_mix(varargin)
%ZLT1_MIX  Self-contained mixed-variable MOO adaptation of ZLT1.
%
% Source: ZLT1, n=10, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-700629849.173,700629849.173] -> orig [-1000,1000]
%   x2   K labels {k2_1,...,k2_129}, 129 levels, permuted embedding in [-1000,1000]
%   x3   D sorted nonuniform grid [-1000,...,1000], 47 values
%   x4   C [-47281.9137244,47281.9137244] -> orig [-1000,1000]
%   x5   D sorted nonuniform grid [-1000,...,1000], 111 values
%   x6   K labels {k6_1,...,k6_95}, 95 levels, permuted embedding in [-1000,1000]
%   x7   C [-828303.185206,828303.185206] -> orig [-1000,1000]
%   x8   K labels {k8_1,...,k8_70}, 70 levels, permuted embedding in [-1000,1000]
%   x9   D sorted nonuniform grid [-1000,...,1000], 26 values
%   x10  C [-424718.078269,424718.078269] -> orig [-1000,1000]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (degenerate). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
%
% Usage:
%   PB = ZLT1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = ZLT1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = ZLT1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [0.739078;0.418991;0.494193;0.353465;0.442216;0.680920;0.459537;0.743588;0.582966;0.715285];   % see centre_shift
lb_orig = [ ...
    -1000; -1000; -1000; -1000; -1000; -1000; -1000; -1000; ...
    -1000; -1000; ...
];
ub_orig = [ ...
    1000; 1000; 1000; 1000; 1000; 1000; 1000; 1000; ...
    1000; 1000; ...
];
lb_C_work = [ ...
    -700629849.1734866; -1000; -1000; -47281.91372441869; -1000; -1000; -828303.1852064726; -1000; ...
    -1000; -424718.0782689858; ...
];
ub_C_work = [ ...
    700629849.1734866; 1000; 1000; 47281.91372441869; 1000; 1000; 828303.1852064726; 1000; ...
    1000; 424718.0782689858; ...
];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K', 'D', 'C'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72', 'k2_73', 'k2_74', 'k2_75', 'k2_76', 'k2_77', 'k2_78', 'k2_79', 'k2_80', ...
    'k2_81', 'k2_82', 'k2_83', 'k2_84', 'k2_85', 'k2_86', 'k2_87', 'k2_88', 'k2_89', 'k2_90', ...
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96', 'k2_97', 'k2_98', 'k2_99', 'k2_100', ...
    'k2_101', 'k2_102', 'k2_103', 'k2_104', 'k2_105', 'k2_106', 'k2_107', 'k2_108', 'k2_109', 'k2_110', ...
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118', 'k2_119', 'k2_120', ...
    'k2_121', 'k2_122', 'k2_123', 'k2_124', 'k2_125', 'k2_126', 'k2_127', 'k2_128', 'k2_129'};
K2_embed  = [ ...
    482.9084259560439; -976.7620368809097; 79.56932394100249; -390.8095100440062; -1000; -769.7847477220432; -292.8468338134134; -163.8925667569242; ...
    -186.2622164441661; -790.4662049663319; -333.0548575380275; 853.2675133883963; -922.7035543221531; 645.2916212652597; 889.3399148715894; 187.2314914592198; ...
    -837.2818111801059; 514.599160309125; -928.2063528126853; 420.6961959481093; -371.8966819929914; 271.9210215601402; -480.3619638386879; -998.7079209957615; ...
    -445.5363230895663; -700.8057429853338; -675.444428081482; -352.6456997382838; -999.51171875; -592.0269138138145; -229.9439247905806; -713.0371201370901; ...
    105.9260004847649; 451.6078994897948; -993.1803661302548; -22.17143234239904; -990.1273587922973; -960.3007694529593; -998.129484270784; -577.0338667199505; ...
    27.96476953049728; -891.5557073341361; 0; 390.1719229290825; 713.014578527622; -999.1658309372381; -991.7360037004089; 612.0263509072372; ...
    579.1567559546825; 300.9096491181785; -995.5972292910546; -999.9074880025323; -984.2672920865438; -819.3820421835686; -800.3833970359722; -497.2824348147239; ...
    -999.7551968060044; -662.3104101986821; -952.247171319928; -561.7242324405544; -938.5082178612306; -546.0961292577406; -898.2790971366762; -648.8714659727095; ...
    -986.3976474484981; -810.0212445830388; -736.6116732648467; -70.85146807149113; -916.962269801261; 817.6000917923848; 962.7048642509856; -997.4228361117717; ...
    -828.4681132819082; -606.7052723687472; 215.0833862453662; 1000; 546.6814801767362; -884.5799852766393; -970.7893983322025; -845.8255200836213; ...
    -999.9824722541047; -208.2787989966896; -141.1682505020491; -943.3132885047626; 925.8185994900289; -747.9590591794494; -933.4735830000408; -854.1016562078883; ...
    -862.1126689507497; -272.2263035406132; -877.3492953364463; -688.2755291134367; -994.4656258917979; -973.8752360020935; 243.3127470659385; -988.3494858885024; ...
    -869.86104213632; -759.0160295410583; -118.0876789937087; -981.9540362451112; -967.5007847020754; -979.453648632856; -409.3859026385175; -910.9796341161978; ...
    132.6542674214977; 678.953916322138; -780.2674017291987; -313.1224623965352; 159.7556066920185; -724.9717323332447; -530.1476919857022; -513.8770715889582; ...
    -94.64927410271196; -964.0057566411856; -956.3823660323662; 747.4749435796139; -635.1256055823887; -46.69270333429574; 2.713882605876961; 330.2800610054378; ...
    782.3363405139705; 53.58274693058684; -904.7528322716132; -251.2592153470663; -463.1138559235325; -947.8918873048553; -996.5809292222586; 360.0336804836365; ...
    -427.6275917968866; ...
];
D3_orig = [ ...
    -1000; -997.967334581464; -992.9218478996036; -985.3146548864952; -975.352442807617; -963.169136039604; -948.8626581569617; -932.5095427263027; ...
    -914.17222080919; -893.9031681573749; -871.7474825303774; -847.744590414388; -821.9294330123064; -794.3333222159804; -764.9845776130791; -733.9090126910781; ...
    -701.1303139159401; -666.6703416967835; -630.5493731018743; -592.7863002890543; -553.3987946906963; -512.4034443178007; -469.8158696814531; -379.9222704096127; ...
    -332.643470145631; -283.8270312155171; -233.4849715795469; -181.6287666311576; -128.2693924893109; -73.41736444078504; -17.0827712216103; 0; ...
    40.72469429045691; 99.99570749478039; 160.721287196679; 222.8927731071064; 286.5018054250784; 351.5403062568766; 418.0004626610501; 485.8747111374387; ...
    555.1557234029694; 625.8363933176315; 697.9098248415546; 771.3693209190137; 846.2083731979064; 922.4206525041709; 1000; ...
];
D5_orig = [ ...
    -1000; -999.5768219213811; -998.5264083411348; -996.9426763144007; -994.8686558052259; -992.3322283625699; -989.3537805732917; -985.9492458651822; ...
    -982.1316216830926; -977.9118328883392; -973.2992683272367; -968.3021361507778; -962.92771072442; -957.1825108318793; -951.0724322927962; -944.6028491849371; ...
    -937.7786927641121; -930.6045141216342; -923.0845347150591; -915.222687679168; -907.0226520074291; -898.4878811371663; -889.6216270831028; -880.4269609873934; ...
    -870.906790753868; -861.063876286651; -850.9008427430674; -840.4201921272801; -829.6243134871379; -818.5154919271597; -807.0959166117864; -795.367687902391; ...
    -783.3328237471061; -770.9932654229094; -758.3508827135217; -745.4074785937198; -732.1647934800449; -718.6245090991167; -704.788252017473; -690.6575968707796; ...
    -676.2340693251506; -661.519148799013; -646.5142709703081; -631.220830090715; -615.640181125942; -599.7736417388438; -583.6224941301834; -567.1879867501509; ...
    -550.4713358923013; -533.4737271802869; -516.1963169566561; -498.6402335820157; -480.806578652; -462.6964281387401; -444.3108334628656; -406.7174005370562; ...
    -387.511551151664; -368.0342370706753; -348.2864009595423; -328.2689661770726; -307.9828374882405; -287.428901739353; -266.6080284981283; -245.5210706610503; ...
    -224.1688650301533; -202.5522328612312; -180.6719803852967; -158.5288993049809; -136.123767267428; -113.4573483151287; -90.53039331601781; -67.34364037407727; ...
    -43.89781522158103; -20.19363159405054; 0; 3.768208411097703; 27.98701399128936; 52.46210531006363; 77.19281318207845; 102.1784787711076; ...
    127.4184533003363; 152.9120977743025; 178.6587827118828; 204.6578878897471; 230.9088020957577; 257.4109228918053; 284.1636563856202; 311.1664170111119; ...
    338.41862731683; 365.9197177621493; 393.6691265208235; 421.6662992915467; 449.9106891152164; 478.4017561985743; 507.1389677439431; 536.1217977847898; ...
    565.3497270268454; 594.8222426945476; 624.53883838257; 654.499013912219; 684.7022751924903; 715.1481340855953; 745.8361082767578; 776.7657211481203; ...
    807.9365016565739; 839.3479842153718; 870.9997085793575; 902.8912197336765; 935.0220677858242; 967.3918078609097; 1000; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42', 'k6_43', 'k6_44', 'k6_45', 'k6_46', 'k6_47', 'k6_48', 'k6_49', 'k6_50', ...
    'k6_51', 'k6_52', 'k6_53', 'k6_54', 'k6_55', 'k6_56', 'k6_57', 'k6_58', 'k6_59', 'k6_60', ...
    'k6_61', 'k6_62', 'k6_63', 'k6_64', 'k6_65', 'k6_66', 'k6_67', 'k6_68', 'k6_69', 'k6_70', ...
    'k6_71', 'k6_72', 'k6_73', 'k6_74', 'k6_75', 'k6_76', 'k6_77', 'k6_78', 'k6_79', 'k6_80', ...
    'k6_81', 'k6_82', 'k6_83', 'k6_84', 'k6_85', 'k6_86', 'k6_87', 'k6_88', 'k6_89', 'k6_90', ...
    'k6_91', 'k6_92', 'k6_93', 'k6_94', 'k6_95'};
K6_embed  = [ ...
    754.1194453613271; -517.0177484570618; 899.3890617723173; 399.2238280241547; -346.0147174434658; -999.963227500814; -992.8269283373788; 526.8396644080121; ...
    -397.963529983262; -837.8351955383124; -319.0955884766928; -825.7902137344956; -710.7179782814499; 570.8277640834929; -870.9927379055136; -800.1753095533328; ...
    0; 358.1230365610504; 317.7352574639219; -726.9737506072696; 200.8140716116366; -539.0099309229252; -999.8059135857005; -174.8836308987796; ...
    -998.249947177202; 1000; -979.2875996182273; -908.4919750007346; -676.5482012869917; 801.7941381584055; -975.5576944554048; -205.022047029441; ...
    163.2422805316412; -994.5932148065116; -951.2476969380857; -916.712626272991; -996.0757339511439; -640.1330666028821; -971.4628166613691; 19.86616511026295; ...
    441.0411836894434; -560.406605998852; -144.0890306554547; -581.2124722800118; -956.8945891025757; -899.8165044008524; -945.1913059109465; -924.4855389553649; ...
    -938.7173437778883; 278.0569121556157; -990.7631658241901; -742.6838017656261; -931.8179659138368; 126.3653303699346; -988.3891078405479; 239.0843947743178; ...
    -813.2388869881505; -985.6926850479427; -966.9934176136425; -757.853495662826; -693.9111988287364; -860.4302783947157; 90.17950031181431; -601.4322850954093; ...
    -80.5152355544476; -962.1403007865218; -658.6238469189975; -47.728109645573; -372.3025973657589; 483.5786291785062; -112.6342266351692; 615.5463781778953; ...
    -999.4864128390672; -982.6624713174957; 850.2162400117475; -786.5936761019166; -881.0735810089666; 54.68103924848856; -890.679295380622; -447.421985216346; ...
    -423.001861773855; -998.9756057638333; -997.2892707131106; -471.2283401121732; -849.3798433339999; -14.26893582445621; -291.5409522565832; -263.3465929498274; ...
    -234.5083359923939; 660.9989323955479; 707.1888286221456; -1000; -494.4254149699487; 949.3158925318351; -772.4882772949298; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44', 'k8_45', 'k8_46', 'k8_47', 'k8_48', 'k8_49', 'k8_50', ...
    'k8_51', 'k8_52', 'k8_53', 'k8_54', 'k8_55', 'k8_56', 'k8_57', 'k8_58', 'k8_59', 'k8_60', ...
    'k8_61', 'k8_62', 'k8_63', 'k8_64', 'k8_65', 'k8_66', 'k8_67', 'k8_68', 'k8_69', 'k8_70'};
K8_embed  = [ ...
    -244.19288851805; -909.4682698627576; -884.8885604117662; -789.5905641783457; -997.8485257276985; -963.5870199296728; 547.1493268083279; -392.4381793714775; ...
    -856.8013300050546; -998.9213434395469; -975.6143339374838; -162.911939454083; -204.1576665954813; -491.4341024031506; -920.4855260415444; -940.0650515305882; ...
    -750.225917207805; -522.1706636318072; 110.5476602717374; -357.1399003338424; -996.3244681681264; -706.870016811401; -999.9227689075809; 797.6188901805824; ...
    -120.4454694885105; 863.6815437964074; 487.9343912582253; -283.0279743867154; -1000; -956.4989776731441; -984.9348243179761; -683.6614454513813; ...
    -994.3068165419007; 264.4213824114147; 607.7166022882329; 160.5467312029748; -871.2916828841754; 14.37888996844492; 732.9428232815299; -825.0764837844572; ...
    -969.9511975582265; -980.600426686181; 0; -991.7580974748807; -426.5792109202921; -770.4002276520209; -31.80998253450809; 211.8348636992562; ...
    1000; -897.6084381871881; -580.3200903634901; 318.3155126013805; 373.5263829180694; -841.4014698753118; -320.6734295336126; 931.1391499823194; ...
    -76.74814629352272; -988.6444507114957; -729.0537221539304; -807.8111389695499; -948.6652797542979; -459.5740967664116; -551.7953936062198; -999.5923718503815; ...
    430.0630280494377; 669.6449008374605; -659.414908485157; -930.6782385982792; -607.7567448886078; 61.82822395793073; ...
];
D9_orig = [ ...
    -1000; -993.9083073961092; -978.787494289024; -955.989506488505; -926.1337648175506; -889.6216270831028; -846.7465603305104; -797.7379279156071; ...
    -742.782829413419; -682.0385293426961; -615.640181125942; -543.7059419532844; -383.6377750618539; -295.6825568539618; -202.5522328612312; -104.3177890256666; ...
    -1.044738781664478; 0; 107.2061495487201; 220.3782580798545; 338.41862731683; 461.2775446689734; 588.9081970449706; 721.2663750330048; ...
    858.3102190539773; 1000; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
ProblemData = { ...
    [-700629849.1734866; 700629849.1734866]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [-47281.91372441869; 47281.91372441869]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [-828303.1852064726; 828303.1852064726]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [-424718.0782689858; 424718.0782689858]; ... % x10 C
};
x_anchor = {0, 'k2_43', 0, 0, 0, 'k6_17', 0, 'k8_43', 0, 0};
anchors_set = [ ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000; ...
    0 -1000 1000];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], []}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'ZLT1_mix';
PB.problem = 'ZLT1';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 10; PB.n = 10; PB.nobj = 3; PB.m = 3;
PB.var_types = var_types;
PB.type_counts = struct('C', 4, 'D', 3, 'K', 3);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor; PB.centre_knots = centre_knots;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.D3_vals = D3_vals; PB.D3_orig = D3_orig;
PB.D5_vals = D5_vals; PB.D5_orig = D5_orig;
PB.K6_labels = K6_labels; PB.K6_embed = K6_embed;
PB.K8_labels = K8_labels; PB.K8_embed = K8_embed;
PB.D9_vals = D9_vals; PB.D9_orig = D9_orig;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'degenerate';
PB.pf_expression = 'f1 = (x1-1)^2, f2 = f3 = 1 + x1^2, x1 in [0,1]';
PB.ps_expression = 'x1 in [0,1], x_i = 0 for i = 2..n';
PB.ideal_point = [0;1;1];
PB.nadir_point = [1;2;2];
PB.reference_point_default = [2.2;2.2;2.2];
PB.continuous_front = 'part';
PB.pareto_note = 'ZLT1_mix: Tri-objective; no value of x2 or x3 is strictly between 0 and 2, so they are 0 on the front, which is a curve. Only the point (0,2,2) belongs to the continuous front. The hypervolume is not given.';
PB.core = @(xh) ZLT1_orig(xh);
PB.decode = @(xr) decode(xr, PB);
PB.encode = @(xo) encode(xo, PB);
PB.func_F = @(xr) objective(xr, PB);
PB_cached = PB;
else
    PB = PB_cached;
end

if nargin == 0
    varargout{1} = PB; return
end
arg1 = varargin{1};
if ischar(arg1) || (isstring(arg1) && isscalar(arg1))
    key = lower(char(arg1));
    switch key
        case {'problemdata','bounds','domain'}
            varargout{1} = PB.ProblemData; return
        case 'var_types'
            varargout{1} = PB.var_types; return
        case 'info'
            varargout{1} = PB; return
        otherwise
            error('Unknown string argument: %s', char(arg1));
    end
end
varargout{1} = PB.func_F(arg1);
end

function [xa, A] = move_anchors(xa, A, vt, PD, E, lb, ub, tk)
% x_anchor is the centre and anchors_set the reference values (end points, quarters), as the algorithm sees them:
% C keeps the value, D takes the nearest exposed value, K the level whose hidden position is nearest.
for j = 1:numel(vt)
    if vt{j} == 'C' || isnan(tk(j)), continue; end
    a = lb(j); b = ub(j);
    if vt{j} == 'D'
        s = PD{j}{1}; s = s(:); w = s;
    else
        w = E{j}(:); s = exposed_grid(w, a, b, tk(j));
    end
    [~, i] = min(abs(s - (a + b)/2));
    if vt{j} == 'D', xa{j} = s(i); else, xa{j} = PD{j}{i}; end
    for c = 1:size(A, 2)
        [~, i] = min(abs(s - A(j, c))); A(j, c) = w(i);
    end
end
end

function u = centre_shift(t, tk)
% Coordinate-wise increasing piecewise-affine bijection of [0,1] with T(0) = 0, T(tk) = 1/2, T(1) = 1
% (identity where tk is NaN). It moves the optimum away from the centre and keeps the Pareto front.
u = t;
for i = 1:numel(t)
    if isnan(tk(i)), continue; end
    if t(i) <= tk(i)
        u(i) = 0.5*(t(i)/tk(i));
    else
        u(i) = 1 - 0.5*((1 - t(i))/(1 - tk(i)));
    end
end
end

function s = exposed_grid(v, a, b, tk)
% Values shown to the algorithm for the grid v of [a,b]: inverse of centre_shift, end points kept exactly.
u = (v - a)/(b - a);
s = a + (2*u*tk)*(b - a);
i = u > 0.5;
s(i) = b - (2*(1 - u(i))*(1 - tk))*(b - a);
s(v == a) = a; s(v == b) = b;
end

function v = from_grid(val, grid, orig, name)
v = check_D(val, grid, name);
v = orig(find(grid == v, 1));
end

function F = objective(xr, PB)
xh = decode(xr, PB);
F = PB.core(xh);
F = F(:);
end

function xh = decode(xr, PB)
if ~iscell(xr) || numel(xr) ~= 10
    error('ZLT1_mix: input must be a cell array with exactly 10 entries.');
end
xh = zeros(10,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1), PB.centre_knots(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
xh(3) = from_grid(xr{3}, PB.D3_vals, PB.D3_orig, 'x3');
tmp = check_C(xr{4}, PB.lb_C_work(4), PB.ub_C_work(4), 'x4');
xh(4) = map_C_to_orig(tmp, PB.lb_C_work(4), PB.ub_C_work(4), PB.lb_orig(4), PB.ub_orig(4), PB.centre_knots(4));
xh(5) = from_grid(xr{5}, PB.D5_vals, PB.D5_orig, 'x5');
xh(6) = check_K(xr{6}, PB.K6_labels, PB.K6_embed, 'x6');
tmp = check_C(xr{7}, PB.lb_C_work(7), PB.ub_C_work(7), 'x7');
xh(7) = map_C_to_orig(tmp, PB.lb_C_work(7), PB.ub_C_work(7), PB.lb_orig(7), PB.ub_orig(7), PB.centre_knots(7));
xh(8) = check_K(xr{8}, PB.K8_labels, PB.K8_embed, 'x8');
xh(9) = from_grid(xr{9}, PB.D9_vals, PB.D9_orig, 'x9');
tmp = check_C(xr{10}, PB.lb_C_work(10), PB.ub_C_work(10), 'x10');
xh(10) = map_C_to_orig(tmp, PB.lb_C_work(10), PB.ub_C_work(10), PB.lb_orig(10), PB.ub_orig(10), PB.centre_knots(10));
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 10, error('ZLT1_mix: the point must have 10 numbers.'); end
xr = cell(1, 10);
t = centre_shift_inverse((xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)), PB.centre_knots(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
xr{3} = PB.D3_vals(level_of(xo(3), PB.D3_orig, 'x3'));
t = centre_shift_inverse((xo(4) - PB.lb_orig(4))/(PB.ub_orig(4) - PB.lb_orig(4)), PB.centre_knots(4)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{4} = PB.lb_C_work(4) + t*(PB.ub_C_work(4) - PB.lb_C_work(4)); if t == 1, xr{4} = PB.ub_C_work(4); end
xr{5} = PB.D5_vals(level_of(xo(5), PB.D5_orig, 'x5'));
xr{6} = PB.K6_labels{level_of(xo(6), PB.K6_embed, 'x6')};
t = centre_shift_inverse((xo(7) - PB.lb_orig(7))/(PB.ub_orig(7) - PB.lb_orig(7)), PB.centre_knots(7)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{7} = PB.lb_C_work(7) + t*(PB.ub_C_work(7) - PB.lb_C_work(7)); if t == 1, xr{7} = PB.ub_C_work(7); end
xr{8} = PB.K8_labels{level_of(xo(8), PB.K8_embed, 'x8')};
xr{9} = PB.D9_vals(level_of(xo(9), PB.D9_orig, 'x9'));
t = centre_shift_inverse((xo(10) - PB.lb_orig(10))/(PB.ub_orig(10) - PB.lb_orig(10)), PB.centre_knots(10)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{10} = PB.lb_C_work(10) + t*(PB.ub_C_work(10) - PB.lb_C_work(10)); if t == 1, xr{10} = PB.ub_C_work(10); end
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('ZLT1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function t = centre_shift_inverse(u, tk)
% Inverse of centre_shift: fraction of the original interval -> fraction of the working interval.
t = u;
for i = 1:numel(u)
    if isnan(tk(i)), continue; end
    if u(i) <= 0.5
        t(i) = 2*u(i)*tk(i);
    else
        t(i) = 1 - 2*(1 - u(i))*(1 - tk(i));
    end
end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('ZLT1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('ZLT1_mix: %s=%g outside [%g,%g].', name, val, a, b);
end
v = double(val);
end

function xorig = map_C_to_orig(xwork, lbw, ubw, lbo, ubo, tk)
if abs(ubw - lbw) <= 1e-14
    t = 0;
else
    t = (xwork - lbw) / (ubw - lbw);
end
t = max(0, min(1, t));
t = centre_shift(t, tk);
xorig = lbo + t * (ubo - lbo);
end

function v = check_D(val, grid, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('ZLT1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('ZLT1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('ZLT1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('ZLT1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = ZLT1_orig(x)
% ZLT1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example ZLT1, see the previous cited paper for the original reference.
%
%   In the above paper the number of variables was set equal to 100. 
%   We selected n=10 as default.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a n-dimensional vector, where n = 10
%
%   Problem characteristics:
%   n = 10 variables; M = 3 objectives.
%   Bounds: x1 in [-1000,1000], x2 in [-1000,1000], x3 in [-1000,1000], x4 in [-1000,1000], x5 in [-1000,1000], x6 in [-1000,1000], x7 in [-1000,1000], x8 in [-1000,1000], x9 in [-1000,1000], x10 in [-1000,1000]
%
%   Output: f is a M-dimensional vector (M=3) with the function values
% Parameters
n = 10;  % number of variables
M = 3;   % number of objective functions
% Initialize the vector of objective functions
f = zeros(M, 1);
% Calculate the M objective functions
for m = 1:M
    % Main term: (x_m - 1)^2
    f(m) = (x(m) - 1)^2;
    
    % Add the squares of all the other variables
    for i = 1:n
        if i ~= m
            f(m) = f(m) + x(i)^2;
        end
    end
end
% This problem has no inequality constraints
end

