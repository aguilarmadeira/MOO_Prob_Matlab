function varargout = DTLZ4_mix(varargin)
%DTLZ4_MIX  Self-contained mixed-variable MOO adaptation of DTLZ4.
%
% Source: DTLZ4, n=12, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C,D,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,291295.214629] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_127}, 127 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 57 values
%   x4   C [0,856629.858443] -> orig [0,1]
%   x5   D sorted nonuniform grid [0,...,1], 57 values
%   x6   K labels {k6_1,...,k6_59}, 59 levels, permuted embedding in [0,1]
%   x7   C [0,223.916154851] -> orig [0,1]
%   x8   K labels {k8_1,...,k8_27}, 27 levels, permuted embedding in [0,1]
%   x9   D sorted nonuniform grid [0,...,1], 73 values
%   x10  C [0,657551.053544] -> orig [0,1]
%   x11  D sorted nonuniform grid [0,...,1], 52 values
%   x12  K labels {k12_1,...,k12_108}, 108 levels, permuted embedding in [0,1]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (sphere). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
%
% Usage:
%   PB = DTLZ4_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = DTLZ4_mix(xcell)              % also valid; PB is memoized persistently
%   PD = DTLZ4_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [NaN;NaN;0.383575;0.226070;0.460028;0.483413;0.631209;0.217784;0.288653;0.439000;0.768325;0.297511];   % see centre_shift
lb_orig = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; 0; 0; ...
];
ub_orig = [ ...
    1; 1; 1; 1; 1; 1; 1; 1; ...
    1; 1; 1; 1; ...
];
lb_C_work = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; 0; 0; ...
];
ub_C_work = [ ...
    291295.2146290056; 1; 1; 856629.8584432974; 1; 1; 223.9161548513845; 1; ...
    1; 657551.0535437256; 1; 1; ...
];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K', 'D', 'C', 'D', 'K'};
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
    'k2_121', 'k2_122', 'k2_123', 'k2_124', 'k2_125', 'k2_126', 'k2_127'};
K2_embed  = [ ...
    0.07159933499747269; 0.1195415042408041; 0.06757591701427219; 0.003541161079008751; 0.8894994466151904; 0.007063153588351439; 0.09378762769466467; 0.7864703148625742; ...
    0.03727954813933471; 0.6755099620819267; 0.1490082606632316; 0.0002535447783759595; 0.07575913112000618; 0.001775385687232841; 0.2787833413898064; 0.04013692966633287; ...
    0.7377102891852432; 9.101452182454766e-06; 0.000433150382379106; 0.5470830675379204; 0.1251332656786865; 0.2698270939427608; 0.0009712834478342614; 0.8718131171683238; ...
    0.02061421078680685; 0.08906959708641024; 0.02705764328423417; 0.02943512515158411; 0.1753485971579777; 0.5605768498792567; 0.001338217363208955; 0.06368756885826761; ...
    0.05993296292492182; 0.01356553727584964; 0.5206689159983203; 0.004291160289852588; 0.3163280747819717; 0.8370603292200594; 0.6164814753443587; 0.1428110974416723; ...
    0.3998590913045165; 0.5742628099955116; 0.4111089181571743; 1; 0.7537614912817806; 0.2118439848354459; 0.8543336437299677; 0.02479611978652466; ...
    0.161865957141088; 0.04945801632282962; 0.05631075153941328; 0.9623271443526171; 0.3066821026226881; 0.1036528585905691; 0.5337806841219158; 0.4579415326240115; ...
    0.8199924730049105; 0.2356939905256168; 0.04311814737936794; 0.1967626347195643; 0.4225412423430314; 0.002286181424414137; 0.3887909197944219; 0.01066889237261745; ...
    0.4824693936254196; 0.1140982844017542; 0.7218602641480409; 0.25; 0.2879106459233802; 0.2042221046859763; 0.5077469746717251; 0.9438064894968293; ...
    0.3566678283122591; 0.9073933256446679; 0.02264887979541998; 0.2275789462597901; 0.2524240489419776; 0.4459567218456484; 0.05281956612645669; 0.008169361287518112; ...
    0.03193020472180132; 0.495014066702932; 0.002873777472949767; 0.6022143554949208; 0.1367669451343447; 0.377903555740975; 0.04622468902698076; 0.9810580889456052; ...
    0.1553595219684217; 0.6456022116492058; 0.1823268993872381; 0.1088024568301263; 0.2196292700631586; 0.6604573358554925; 0.2610409751564345; 0.01687553298453479; ...
    0.8031293708484842; 0.08449299890601486; 0.7062106892330272; 0.75; 4.803775261708115e-05; 0.3261487443175255; 0; 0.9254954443715241; ...
    0.5881417220300151; 0.09864831270570812; 0.5; 0.1685286308920595; 0.4701121518594906; 0.1308747048591663; 0.6907608335269508; 0.3671961452516068; ...
    0.3463177386689404; 0.2439753713764724; 0.3361450037055101; 0.7700145934558577; 0.297209928471291; 0.005126464772080319; 0.08005659513165221; 0.009370541835906819; ...
    0.0001271164345699025; 0.0186903602282925; 0.03454448774021393; 0.4341569000655011; 0.006049642533612851; 0.0006709245640169252; 0.01206653789990599; ...
];
D3_orig = [ ...
    0; 0.000713282471122541; 0.002483793828099918; 0.005153233363605948; 0.008649072464655282; 0.01292431573818477; 0.01794460082993415; 0.02368307135172497; ...
    0.03011781962437861; 0.0372304313857437; 0.04500508138437487; 0.05342793447492993; 0.0624867294424931; 0.07217047863342067; 0.08246924442330589; 0.09337396860317497; ...
    0.1048763393570154; 0.1169686856502862; 0.1296438920584675; 0.1428953291358533; 0.1567167958014218; 0.1711024711574641; 0.1860468738115946; 0.2015448272389036; ...
    0.2175914300587795; 0.2341820303496477; 0.251312203310701; 0.268977731720391; 0.3058989227682142; 0.3251470438587543; 0.344915411783268; 0.3652006252147411; ...
    0.3859994120582567; 0.4073086207234558; 0.4291252122289522; 0.4514462530376032; 0.4742689085363236; 0.4975904370864088; 0.5; 0.5214081845805791; ...
    0.5457195794515658; 0.5705221280843046; 0.5958134105899568; 0.6215910769051952; 0.6478528431846666; 0.6745964884583708; 0.7018198515289902; 0.729520828087058; ...
    0.7576973680243188; 0.7863474729277848; 0.8154691937388635; 0.8450606285635704; 0.8751199206212834; 0.905645256320752; 0.9366348634532007; 0.9680870094933417; ...
    1; ...
];
D5_orig = [ ...
    0; 0.000713282471122541; 0.002483793828099918; 0.005153233363605948; 0.008649072464655282; 0.01292431573818477; 0.01794460082993415; 0.02368307135172497; ...
    0.03011781962437861; 0.0372304313857437; 0.04500508138437487; 0.05342793447492993; 0.0624867294424931; 0.07217047863342067; 0.08246924442330589; 0.09337396860317497; ...
    0.1048763393570154; 0.1169686856502862; 0.1296438920584675; 0.1428953291358533; 0.1567167958014218; 0.1711024711574641; 0.1860468738115946; 0.2015448272389036; ...
    0.2175914300587795; 0.2341820303496477; 0.251312203310701; 0.268977731720391; 0.3058989227682142; 0.3251470438587543; 0.344915411783268; 0.3652006252147411; ...
    0.3859994120582567; 0.4073086207234558; 0.4291252122289522; 0.4514462530376032; 0.4742689085363236; 0.4975904370864088; 0.5; 0.5214081845805791; ...
    0.5457195794515658; 0.5705221280843046; 0.5958134105899568; 0.6215910769051952; 0.6478528431846666; 0.6745964884583708; 0.7018198515289902; 0.729520828087058; ...
    0.7576973680243188; 0.7863474729277848; 0.8154691937388635; 0.8450606285635704; 0.8751199206212834; 0.905645256320752; 0.9366348634532007; 0.9680870094933417; ...
    1; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42', 'k6_43', 'k6_44', 'k6_45', 'k6_46', 'k6_47', 'k6_48', 'k6_49', 'k6_50', ...
    'k6_51', 'k6_52', 'k6_53', 'k6_54', 'k6_55', 'k6_56', 'k6_57', 'k6_58', 'k6_59'};
K6_embed  = [ ...
    0.7344144919868236; 0.4099366942646279; 0.9591189440806785; 0.6036812324495172; 0.8803254760409465; 0.06031520770134368; 0.2055246071643517; 0.01471542519858439; ...
    0.2223519183280921; 0.9192297686826044; 0.0008182081983731909; 1; 0.5; 0.06867227857965479; 0.08731706369827119; 0.03893963148806869; ...
    0.09763089024254101; 0.543854652971891; 0.4608622251813181; 0.3399828054130649; 0.7003269284791015; 0.01142759494068027; 0.1326871409336396; 0.7694507728023398; ...
    0.2775378479095225; 0.1203039246740956; 0.5733127648559224; 0.6349679212179821; 0; 0.3183455748073327; 0.4349647588900771; 0.2399566352097307; ...
    0.3624544593466179; 0.805443168807645; 0.3857694859353633; 0.04546328090393515; 0.01849759471797223; 0.07766847983967558; 0.0329974288484379; 0.1086224569355003; ...
    0.006251843694728182; 0.001631987374597451; 0.0003092037875016459; 0.02762083865528891; 0.02279333145559322; 0.1596047636627301; 0.1457836604313419; 0.4876375143288929; ...
    0.2975336718426332; 0.002788051719592366; 0.05258358923876331; 0.004318528761650651; 5.858316289300069e-05; 0.6671805968329225; 0.5152989280433321; 0.258348694420488; ...
    0.8423989930000421; 0.1741614736027181; 0.008613681004251292; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27'};
K8_embed  = [ ...
    0.1009401544387394; 0.267105595873055; 0.5; 0.07838735086544352; 0.1563503851402328; 0.2263451799111488; 0.3118544339565853; 0.1268838679399454; ...
    0; 0.000401849992788396; 0.005612482194179324; 0.4710560729266132; 0.3606960415397722; 0.02962285861716651; 0.04288439236763809; 0.6696970699848848; ...
    1; 0.002120976977713276; 0.4137309182859328; 0.0590853664859649; 0.825222280179704; 0.9101646956939311; 0.01912458303861443; 0.5327653291862174; ...
    0.01119458360263941; 0.7450934941138824; 0.5989495903719194; ...
];
D9_orig = [ ...
    0; 0.00045373419078884; 0.001579994221511743; 0.003278081636440631; 0.005501859438166676; 0.008221432854975171; 0.01141494326053629; 0.01506530673361125; ...
    0.01915858733228839; 0.02368307135172497; 0.02862869201199959; 0.03398664848212251; 0.03974914114181265; 0.0459091805102731; 0.05246044505269665; 0.05939717264918677; ...
    0.06671407597632657; 0.07440627532545799; 0.08246924442330589; 0.0908987661380824; 0.09969089582990998; 0.1088419307016241; 0.1183483839226365; 0.1282069625950612; ...
    0.1384145488461686; 0.1489681834894415; 0.1598650518147267; 0.1711024711574641; 0.1826778799655618; 0.1945888281356186; 0.2068329684317868; 0.2194080488334252; ...
    0.2323119056838861; 0.2455424575338149; 0.2590976995893758; 0.2729756986897021; 0.3016925666102138; 0.3165278882577212; 0.3316788653575407; 0.3471438620808935; ...
    0.3629212921860603; 0.3790096163301463; 0.3954073395877531; 0.4121130091561485; 0.4291252122289522; 0.4464425740224627; 0.4640637559405534; 0.4819874538656438; ...
    0.5; 0.500212396564616; 0.5187373441997348; 0.5375610869356788; 0.5566824436346978; 0.5761002606327222; 0.5958134105899568; 0.6158207914101202; ...
    0.6361213252230462; 0.65671395742586; 0.677597655778382; 0.6987714095487989; 0.7202342287060057; 0.7419851431553195; 0.7640232020145672; 0.7863474729277848; ...
    0.8089570414140125; 0.8318510102488588; 0.855028498876709; 0.8784886428516134; 0.9022305933050443; 0.9262535164388547; 0.9505565930418927; 0.9751390180288478; ...
    1; ...
];
D11_orig = [ ...
    0; 0.0008440607064311762; 0.00293919009375914; 0.006098063487309055; 0.01023485436702563; 0.01529395087326865; 0.0212346904155697; 0.02802529256626395; ...
    0.03563983293787183; 0.04405652106763959; 0.0532566301909891; 0.06322378852952415; 0.07394348681077204; 0.08540272282723152; 0.09758973692039906; 0.1104938100854273; ...
    0.1241051065593763; 0.1384145488461686; 0.1534137169292048; 0.1690947658734807; 0.1854503576480757; 0.2024736041108709; 0.2201580188723691; 0.2384974763071005; ...
    0.2574861763807885; 0.2973895538570767; 0.3182940047480356; 0.3398272017918958; 0.3619845871747445; 0.3847617944424148; 0.4081546342651809; 0.4321590816927623; ...
    0.456771264701299; 0.4819874538656438; 0.5; 0.5078040530161452; 0.5342175907602856; 0.5612247127670393; 0.5888221747263394; 0.6170068359081715; ...
    0.6457756532560001; 0.675125675957801; 0.7050540404452605; 0.7355579657778785; 0.7666347493739988; 0.7982817630553282; 0.8304964493754016; 0.8632763182058234; ...
    0.8966189435570425; 0.9305219606129493; 0.9649830629608122; 1; ...
];
K12_labels = { ...
    'k12_1', 'k12_2', 'k12_3', 'k12_4', 'k12_5', 'k12_6', 'k12_7', 'k12_8', 'k12_9', 'k12_10', ...
    'k12_11', 'k12_12', 'k12_13', 'k12_14', 'k12_15', 'k12_16', 'k12_17', 'k12_18', 'k12_19', 'k12_20', ...
    'k12_21', 'k12_22', 'k12_23', 'k12_24', 'k12_25', 'k12_26', 'k12_27', 'k12_28', 'k12_29', 'k12_30', ...
    'k12_31', 'k12_32', 'k12_33', 'k12_34', 'k12_35', 'k12_36', 'k12_37', 'k12_38', 'k12_39', 'k12_40', ...
    'k12_41', 'k12_42', 'k12_43', 'k12_44', 'k12_45', 'k12_46', 'k12_47', 'k12_48', 'k12_49', 'k12_50', ...
    'k12_51', 'k12_52', 'k12_53', 'k12_54', 'k12_55', 'k12_56', 'k12_57', 'k12_58', 'k12_59', 'k12_60', ...
    'k12_61', 'k12_62', 'k12_63', 'k12_64', 'k12_65', 'k12_66', 'k12_67', 'k12_68', 'k12_69', 'k12_70', ...
    'k12_71', 'k12_72', 'k12_73', 'k12_74', 'k12_75', 'k12_76', 'k12_77', 'k12_78', 'k12_79', 'k12_80', ...
    'k12_81', 'k12_82', 'k12_83', 'k12_84', 'k12_85', 'k12_86', 'k12_87', 'k12_88', 'k12_89', 'k12_90', ...
    'k12_91', 'k12_92', 'k12_93', 'k12_94', 'k12_95', 'k12_96', 'k12_97', 'k12_98', 'k12_99', 'k12_100', ...
    'k12_101', 'k12_102', 'k12_103', 'k12_104', 'k12_105', 'k12_106', 'k12_107', 'k12_108'};
K12_embed  = [ ...
    0.3023228614668571; 0.1000368918409474; 0.003384378547679904; 0.07321582078582475; 0.002628215403013582; 0.2114122743675421; 0.0009932119460520326; 0.8914958909545783; ...
    0.6085904594065994; 0.1250803150935136; 0.02766851901145717; 0.0003753383260174766; 0.1388397402839338; 0.001981047561585264; 0.05518726626094286; 0.03051651632682618; ...
    0.0367072599641652; 0.2205863259277287; 0.0001881784750858872; 0.8501174553009246; 0.5435836121793163; 0.1769648279832563; 0.7328005425372187; 0.5919366312114002; ...
    0.9777166480564669; 0.004254234036893792; 7.111331484887127e-05; 0.9126164082678488; 0.8098815683662255; 0.1318553420173066; 0.280476353346246; 0.02245398186384265; ...
    0.4127005625951008; 0.03352856518298555; 0.2912801376209766; 0.01387180406196637; 0.6779197322458907; 0.09428072483488185; 0.3994420646457258; 1; ...
    0.9340259618098844; 0.2024647345138004; 0.6601778609914299; 0.001437852144831082; 0.9557256708094355; 0.3864354188825051; 0.6427098406179329; 0.008955667381969923; ...
    0.1937420796220525; 0.05113838385706046; 0.7142298718118756; 0.06842932246996908; 0.3611721293118142; 0.01579383424596115; 0.870663284102218; 0.2396203849343922; ...
    0.5755517188764548; 0.2699100081741286; 0.1059930112308085; 0.52799788061305; 0.007589029118505545; 0.3368994671202037; 0.5126759901535523; 1.347345367698801e-05; ...
    0.01209362074001111; 0.1185128267907659; 0.4540008583700106; 0.006352475212396869; 0.02498191578481577; 0.08336035691592635; 0.1689068863619752; 0.6255144499138935; ...
    0; 0.3736792395540766; 0.5594344672227682; 0.01786285706685484; 0.0006412198290076038; 0.4828185557949917; 0.06383051294532724; 0.153443863760514; ...
    0.8298572653933256; 0.2494835610901325; 0.05941722834498332; 0.1121510197814344; 0.7901892112394607; 0.7707790339517938; 0.4976166490121163; 0.04357467217931892; ...
    0.04726829582704035; 0.7516498692437417; 0.1610671388099093; 0.04005513582781564; 0.439978601581667; 0.5; 0.07819213496669447; 0.2595795872758885; ...
    0.3251310600753534; 0.2299884985997874; 0.3489126789473335; 0.005242204079559193; 0.02008192038210739; 0.426212287137909; 0.6959366674780065; 0.4682803993105388; ...
    0.08872254487588602; 0.01045603171651643; 0.1460353188599518; 0.3136060113496197; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
D11_vals = exposed_grid(D11_orig, lb_orig(11), ub_orig(11), centre_knots(11));
ProblemData = { ...
    [0; 291295.2146290056]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 856629.8584432974]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 223.9161548513845]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [0; 657551.0535437256]; ... % x10 C
    {D11_vals}; ... % x11 D
    K12_labels; ... % x12 K
};
x_anchor = {145647.6073145028, 'k2_107', 0.5, 428314.9292216487, 0.5, 'k6_13', 111.9580774256922, 'k8_3', 0.5, 328775.5267718628, 0.5, 'k12_94'};
anchors_set = [ ...
    0.5 0 1 0 0.25 0.75 1; ...
    0.5 0 1 0 0.25 0.75 1; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], [], [], K12_embed}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'DTLZ4_mix';
PB.problem = 'DTLZ4';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 12; PB.n = 12; PB.nobj = 3; PB.m = 3;
PB.var_types = var_types;
PB.type_counts = struct('C', 4, 'D', 4, 'K', 4);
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
PB.D11_vals = D11_vals; PB.D11_orig = D11_orig;
PB.K12_labels = K12_labels; PB.K12_embed = K12_embed;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'sphere';
PB.pf_expression = 'sum(f_i^2) = 1, f_i >= 0, only the points that the values of x2 give';
PB.ps_expression = 'x1 in [0,1], x2 any of the values of the file, x_i = 0.5 for i = m..n';
PB.ideal_point = [0;0;0];
PB.nadir_point = [1;1;1];
PB.reference_point_default = [1.1;1.1;1.1];
PB.continuous_front = 'part';
PB.pareto_note = 'DTLZ4_mix: The front is a union of slices of the continuous one, one for each value of x2. The ideal and nadir points are the same. Most values of x2 give points close to an edge of the front.';
PB.core = @(xh) DTLZ4_orig(xh);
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
if ~iscell(xr) || numel(xr) ~= 12
    error('DTLZ4_mix: input must be a cell array with exactly 12 entries.');
end
xh = zeros(12,1);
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
xh(11) = from_grid(xr{11}, PB.D11_vals, PB.D11_orig, 'x11');
xh(12) = check_K(xr{12}, PB.K12_labels, PB.K12_embed, 'x12');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 12, error('DTLZ4_mix: the point must have 12 numbers.'); end
xr = cell(1, 12);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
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
xr{11} = PB.D11_vals(level_of(xo(11), PB.D11_orig, 'x11'));
xr{12} = PB.K12_labels{level_of(xo(12), PB.K12_embed, 'x12')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('DTLZ4_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('DTLZ4_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('DTLZ4_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('DTLZ4_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('DTLZ4_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('DTLZ4_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('DTLZ4_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = DTLZ4_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ4.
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
% - Number of variables: n >= M (default n = 12 for M = 3)
% - Number of objectives: M >= 2 (default M = 3)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1]
%
%
% Fixed parameters for DTLZ4
M = 3;  % Number of objectives (fixed)
n = length(x);
% Check minimum dimension
if n < M
    error('DTLZ4 requires n >= M, but n = %d and M = %d', n, M);
end
% Calculate k (number of variables in g function)
k = n - M + 1;
% Ensure x is a column vector
x = x(:);
% Parameter
alpha = 100;
% Initialize objectives
f = zeros(M, 1);
% Transform variables
y = x.^alpha;
% Calculate g(x)
gx = 0;
for i = M:n
    gx = gx + (x(i) - 0.5)^2;
end
% Calculate objectives
% f1
prod_term = 1;
for j = 1:(M-1)
    prod_term = prod_term * cos(0.5*pi*y(j));
end
f(1) = (1 + gx) * prod_term;
% f2 to fM
for i = 2:M
    prod_term = 1;
    for j = 1:(M-i)
        prod_term = prod_term * cos(0.5*pi*y(j));
    end
    f(i) = (1 + gx) * prod_term * sin(0.5*pi*y(M-i+1));
end
end

