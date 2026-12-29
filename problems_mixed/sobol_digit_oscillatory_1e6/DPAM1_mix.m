function varargout = DPAM1_mix(varargin)
%DPAM1_MIX  Self-contained mixed-variable MOO adaptation of DPAM1.
%
% Source: DPAM1, n=10, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-215.038576183,215.038576183] -> orig [-0.3,0.3]
%   x2   K labels {k2_1,...,k2_90}, 90 levels, permuted embedding in [-0.3,0.3]
%   x3   D sorted nonuniform grid [-0.3,...,0.3], 123 values
%   x4   C [-91146.7749607,91146.7749607] -> orig [-0.3,0.3]
%   x5   D sorted nonuniform grid [-0.3,...,0.3], 108 values
%   x6   K labels {k6_1,...,k6_42}, 42 levels, permuted embedding in [-0.3,0.3]
%   x7   C [-250669.202089,250669.202089] -> orig [-0.3,0.3]
%   x8   K labels {k8_1,...,k8_32}, 32 levels, permuted embedding in [-0.3,0.3]
%   x9   D sorted nonuniform grid [-0.3,...,0.3], 69 values
%   x10  C [-55507.2844237,55507.2844237] -> orig [-0.3,0.3]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
%
% Usage:
%   PB = DPAM1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = DPAM1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = DPAM1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [0.351173;0.316999;0.623266;0.762372;0.768935;0.689660;0.427045;0.244882;0.436497;0.295857];   % see centre_shift
lb_orig = [ ...
    -0.3; -0.3; -0.3; -0.3; -0.3; -0.3; -0.3; -0.3; ...
    -0.3; -0.3; ...
];
ub_orig = [ ...
    0.3; 0.3; 0.3; 0.3; 0.3; 0.3; 0.3; 0.3; ...
    0.3; 0.3; ...
];
lb_C_work = [ ...
    -215.0385761830089; -0.3; -0.3; -91146.77496072222; -0.3; -0.3; -250669.2020888338; -0.3; ...
    -0.3; -55507.28442373042; ...
];
ub_C_work = [ ...
    215.0385761830089; 0.3; 0.3; 91146.77496072222; 0.3; 0.3; 250669.2020888338; 0.3; ...
    0.3; 55507.28442373042; ...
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
    'k2_81', 'k2_82', 'k2_83', 'k2_84', 'k2_85', 'k2_86', 'k2_87', 'k2_88', 'k2_89', 'k2_90'};
K2_embed  = [ ...
    -0.1953017246411473; -0.06709530927648466; -0.09407224350355717; -0.2852557095773332; 0.2222585047257721; -0.2981505985098838; 0.07289803833874631; -0.2975464367555163; ...
    0.06075572004091334; -0.3; -0.2790381471281775; -0.2887100336957183; -0.2221791685942326; 0.1238312498220147; -0.2766782013848144; -0.2558728127315484; ...
    -0.2994013909962314; -0.03816207350124068; -0.2999874218944611; 0.003525204869515908; -0.231649572333825; 0.03717124570356567; -0.2715113903056289; -0.217173312805744; ...
    -0.1496362165654242; 0; 0.09788930575090699; 0.1107408106513352; -0.05767019186171229; -0.2940696642768476; -0.1026366540481659; 0.1786072573533092; ...
    0.1371618759037307; -0.1832316166437515; 0.1507339318135718; -0.2916394614029627; 0.3; 0.2074609826947926; 0.1929109659550942; -0.2066108353859026; ...
    -0.2741701303485362; -0.2010505165482748; -0.2119844892268314; -0.2960284715421782; 0.02572646961049019; -0.007233972598175709; 0.1645486509436512; 0.04884722399283908; ...
    -0.2968405227362699; 0.08527547255070206; -0.292915282786513; -0.2998243265033207; -0.1769068089352411; -0.1270672206387032; -0.04802625590923842; -0.2657320386485388; ...
    -0.2986576970938096; -0.2484800797125965; -0.2999336123609554; -0.1109896052136303; -0.25932098490595; -0.2996496039404127; -0.1567529039732902; -0.2902388004143859; ...
    -0.1423174418494233; -0.240411200596564; -0.02807623047352859; 0.2681479457244381; 0.2839472904094573; -0.1191326156427485; -0.1703865431867858; -0.2990727897256742; ...
    -0.2445312102694522; -0.2270039479480973; -0.01776732606783588; -0.2833241790264042; -0.1636691306426431; -0.07630305018761555; -0.1347949726615853; -0.08529487112380427; ...
    -0.295106154832309; -0.2812525785855717; -0.2686995003990452; -0.2626066383648603; -0.2870500155572885; 0.237304720577881; 0.01451156882517185; -0.2361179946420197; ...
    0.2526008103211395; -0.2522599027194976; ...
];
D3_orig = [ ...
    -0.3; -0.2998946332571401; -0.2996330916906023; -0.299238759626511; -0.2987223510583033; -0.2980908081886786; -0.2973492070562218; -0.2965015149113028; ...
    -0.295550967976445; -0.2945002864233949; -0.2933518079728551; -0.2921075763652243; -0.29076940283845; -0.2893389104988373; -0.2878175673414062; -0.28620671145312; ...
    -0.284507570663087; -0.2827212781435871; -0.2808488849916764; -0.2788913705151739; -0.2768496507434731; -0.2747245855449389; -0.2725169846358974; -0.2702276126973707; ...
    -0.2678571937658121; -0.2654064150273563; -0.2628759301176496; -0.2602663620085388; -0.2575783055469763; -0.254812329699155; -0.2519689795432307; -0.2490487780463604; ...
    -0.2460522276557001; -0.242979811728121; -0.2398319958194506; -0.2366092288508151; -0.2333119441670201; -0.2299405604997184; -0.2264954828463017; -0.2229771032739393; ...
    -0.219385801656914; -0.2157219463543371; -0.2119858948344143; -0.2081779942506623; -0.2042985819748178; -0.2003479860906127; -0.1963265258521029; -0.1922345121098189; ...
    -0.1880722477076383; -0.1838400278529662; -0.179538140462531; -0.1751668664858619; -0.1707264802083007; -0.1662172495352153; -0.1616394362589166; -0.156993296309634; ...
    -0.1522790799917767; -0.1474970322065935; -0.1426473926622393; -0.1377303960721676; -0.1327462723426872; -0.122577540110533; -0.1173933689358643; -0.1121429455883946; ...
    -0.1068264784227368; -0.1014441719226588; -0.09599622683092163; -0.09048284027287676; -0.08490420587421235; -0.07926051387320557; -0.07355195122781266; -0.06777870171790387; ...
    -0.06194094604292896; -0.05603886191527641; -0.05007262414957325; -0.04404240474815341; -0.03794837298290787; -0.03179069547371477; -0.02556953626363456; -0.01928505689104404; ...
    -0.01293741645886903; -0.006526771701068856; -5.327704651242327e-05; 0; 0.006482915319619809; 0.01308165539678563; 0.01974279531226353; 0.0264661892664606; ...
    0.03325169348024076; 0.04009916614417774; 0.04700846736964137; 0.05397945914163044; 0.061012005273272; 0.06810597136191071; 0.07526122474671521; 0.08247763446773432; ...
    0.08975507122633819; 0.09709340734698435; 0.1044925167402496; 0.1119522748670746; 0.1194725587041689; 0.1270532467105275; 0.1346942187950128; 0.1423953562849573; ...
    0.150156541895746; 0.1579776597013385; 0.1658585951056925; 0.1737992348150538; 0.1817994668110777; 0.1898591803247509; 0.1979782658110803; 0.2061566149245223; ...
    0.2143941204951219; 0.2226906765053375; 0.2310461780675226; 0.2394605214020433; 0.2479336038160058; 0.2564653236825741; 0.2650555804208538; 0.2737042744763248; ...
    0.2824113073018007; 0.2911765813388985; 0.3; ...
];
D5_orig = [ ...
    -0.3; -0.2998665678602443; -0.2995353623022955; -0.2990359962816916; -0.298382037562139; -0.2975822774656021; -0.2966431440800284; -0.2955696613692555; ...
    -0.2943659275533128; -0.2930353873466023; -0.2915810011431446; -0.2900053570523095; -0.2883107487518592; -0.2864992316773273; -0.2845726648376511; -0.2825327427315106; ...
    -0.2803810202315413; -0.2781189323408372; -0.2757478101257814; -0.2732688937417987; -0.2706833432111005; -0.2679922474358652; -0.2651966318077776; -0.262297464687653; ...
    -0.2592956629656845; -0.2561920968663272; -0.2529875941270673; -0.2496829436540085; -0.2462788987370363; -0.2427761798916996; -0.2391754773827128; -0.2354774534743246; ...
    -0.2316827444450919; -0.2277919623984155; -0.2238056968951808; -0.2197245164307672; -0.2155489697753378; -0.2112795871935558; -0.2069168815575772; -0.2024613493652521; ...
    -0.1979134716738576; -0.1932737149583276; -0.1885425319017979; -0.1837203621253037; -0.1788076328626335; -0.1738047595856255; -0.1687121465845772; -0.1635301875079046; ...
    -0.1582592658647255; -0.1528997554936408; -0.1474520210006363; -0.1419164181687212; -0.1362932943416497; -0.124785833018377; -0.1189021511448557; -0.1129322601385555; ...
    -0.1068764701324152; -0.100735084683052; -0.09450840102199756; -0.0881967102932113; -0.08180029777783759; -0.07531944310709157; -0.06875442046408251; -0.06210549877531796; ...
    -0.05537294189257025; -0.04855700876573155; -0.0416579536072354; -0.034676026048576; -0.02761147128941688; -0.02046453023974243; -0.01323543965547258; -0.005924432267929214; ...
    0; 0.001468263092484823; 0.008942421378058729; 0.01649782121068877; 0.02413424477364412; 0.03185147770791547; 0.03964930901289443; 0.04752753095114887; ...
    0.0554859389570761; 0.06352433154922887; 0.07164251024612267; 0.07984027948534478; 0.08811744654579856; 0.09647382147292349; 0.1049092170067445; 0.113423448512612; ...
    0.1220163339145002; 0.1306876936307436; 0.1394373505120942; 0.1482651297819912; 0.1571708589789412; 0.1661543679009104; 0.1752154885516403; 0.1843540550887973; ...
    0.1935699037738775; 0.2028628729237885; 0.2122328028640343; 0.2216795358834368; 0.2312029161903253; 0.2408027898701354; 0.2504790048443549; 0.2602314108307647; ...
    0.2700598593049184; 0.2799642034628133; 0.2899442981847016; 0.3; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42'};
K6_embed  = [ ...
    -0.2274650350438362; 0.08284184026917124; -0.254482617489326; -0.07983766215451277; -0.09890279736223345; 0.2654757346006861; 0.03100148502426853; -0.296154099849321; ...
    -0.05975781479795936; -0.2052719414489263; 0.168979794520297; -0.1501637826300991; 0.1391329204963714; -0.3; -0.2842365230187742; -0.2744840090974172; ...
    -0.2618992048103798; -0.2988713455308962; -0.2940429259979537; -0.2372869457011466; -0.03864838434644685; 0.1104245216580753; 0.1999776905211986; -0.1169684257562964; ...
    -0.1795529128551709; -0.2462858118610349; -0.1340501079015023; -0.1653257926113311; -0.2685583749169618; -0.2977488005528146; -0.2881180980828452; 0.05637189791613956; ...
    0.3; -0.2913760686580476; -0.01649481531956781; -0.2167998696879445; -0.2995734774629227; 0; 0.232138953399009; -0.2797012173085454; ...
    -0.2999191890905702; 0.006717149539396283; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32'};
K8_embed  = [ ...
    -0.2384939020261734; -0.09041742363093558; -0.2254672353727134; 0.05804631306446206; -0.06438144265677928; -0.2977921264510993; 0; -0.2691634908483634; ...
    -0.299165636735244; 0.02463113134894768; -0.2955962042867846; 0.1699616938201545; -0.1581071223469093; -0.1372439289351791; -0.1146929990188116; 0.2112559556178005; ...
    -0.2500856259112331; -0.2831298679811615; -0.2998419177221402; -0.3; 0.3; -0.2924766512277754; 0.1306815021777094; -0.006890434535702039; ...
    -0.1773207411590171; -0.2883467735449574; -0.0365503541143779; 0.09338629014991529; -0.2602915271181848; -0.210958909381438; 0.2545927609972471; -0.2767566268759381; ...
];
D9_orig = [ ...
    -0.3; -0.2996982583870538; -0.2989492746755191; -0.2978200151973794; -0.2963411619076146; -0.2945325953812815; -0.2924088520084065; -0.2899812929119878; ...
    -0.2872591857506582; -0.2842503203543768; -0.2809613913176272; -0.2773982513554836; -0.2735660873594162; -0.269469547463183; -0.2651128356041282; -0.2604997836983535; ...
    -0.2556339079135368; -0.2505184533460165; -0.245156430051077; -0.2395506424992067; -0.2337037139487436; -0.2276181068281568; -0.2212961399441554; -0.2147400031346214; ...
    -0.2079517698424771; -0.2009334079813837; -0.1936867893855537; -0.1862136980764422; -0.1785158375334774; -0.1705948371206507; -0.1624522577931317; -0.1540895971862196; ...
    -0.1455082941715269; -0.1367097329512987; -0.1184661211566284; -0.1090235971511786; -0.09936887386734081; -0.08950311110718254; -0.07942743164414068; -0.0691429233345511; ...
    -0.05865064105843956; -0.04795160850724789; -0.03704681983396285; -0.02593724117922058; -0.01462381208534463; -0.00310744680887548; 0; 0.008610964459051518; ...
    0.02053055445617136; 0.03265047778899288; 0.0449699099425348; 0.05748804635397409; 0.07020410154490292; 0.08311730830741793; 0.09622691693974439; 0.10953219452751; ...
    0.1230324242671563; 0.1367269048283036; 0.1506149497521767; 0.1646958868834617; 0.1789690578331969; 0.1934338174705106; 0.2080895334412035; 0.2229355857113486; ...
    0.2379713661342255; 0.2531962780390509; 0.268609735840086; 0.2842111646648162; 0.3; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
ProblemData = { ...
    [-215.0385761830089; 215.0385761830089]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [-91146.77496072222; 91146.77496072222]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [-250669.2020888338; 250669.2020888338]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [-55507.28442373042; 55507.28442373042]; ... % x10 C
};
x_anchor = {0, 'k2_26', 0, 0, 0, 'k6_38', 0, 'k8_7', 0, 0};
anchors_set = [ ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3; ...
    0 -0.3 0.3];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], []}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'DPAM1_mix';
PB.problem = 'DPAM1';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 10; PB.n = 10; PB.nobj = 2; PB.m = 2;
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
PB.pf_type = 'disconnected';
PB.pf_expression = 'f1 = 0.968912*x1 + 0.247404*x3, f2 = g*exp(-f1/g), g = 11 + z^2 - 10*cos(4*pi*z), z = 0.968912*x3 - 0.247404*x1, on the Pareto set (95 rows of MIXED_FRONTS.csv)';
PB.ps_expression = 'x3 = v, x1 between from and to, for the 95 rows of MIXED_FRONTS.csv; x_i = 0 for i not in {1,3}';
PB.ideal_point = [-0.3648948;0.7352486551550133];
PB.nadir_point = [0.3092935280472363;20.53953673597868];
PB.reference_point_default = [0.3771120494285656;22.52011938862906];
PB.continuous_front = 'part';
PB.pareto_note = 'DPAM1_mix: For each f1, f2 is smallest at one of the values of the discrete variables, which gives an explicit function of f1; the front is where that function is smaller than at every smaller f1. The ends of the arcs were computed numerically. In MIXED_FRONTS.csv, from_included and to_included say which ends of the arcs belong to the set.';
PB.core = @(xh) DPAM1_orig(xh);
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
    error('DPAM1_mix: input must be a cell array with exactly 10 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 10, error('DPAM1_mix: the point must have 10 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('DPAM1_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('DPAM1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('DPAM1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('DPAM1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('DPAM1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('DPAM1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('DPAM1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = DPAM1_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example DPAM1, see the previous cited paper for the original reference.
%
%   In the above paper/papers the number of variables
%   was left undefined. We selected n=10 as default.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 10 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [-0.3,0.3], x2 in [-0.3,0.3], x3 in [-0.3,0.3], x4 in [-0.3,0.3], x5 in [-0.3,0.3], x6 in [-0.3,0.3], x7 in [-0.3,0.3], x8 in [-0.3,0.3], x9 in [-0.3,0.3], x10 in [-0.3,0.3]
%
%
% Check dimension
n = length(x);
if n ~= 10
    error('DPAM1 requires exactly 10 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Define rotation matrix A (sparse, mostly identity)
A = eye(10);
A(1,1) = 0.968912;
A(1,3) = 0.247404;
A(3,1) = -0.247404;
A(3,3) = 0.968912;
% Transform variables
y = A * x;
% Calculate g(x)
sum_term = 0;
for i = 2:n
    sum_term = sum_term + (y(i)^2 - 10*cos(4*pi*y(i)));
end
gx = 1 + 10*(n-1) + sum_term;
% Objective functions
f = zeros(2, 1);
f(1) = y(1);
f(2) = gx * exp(-y(1)/gx);
end

