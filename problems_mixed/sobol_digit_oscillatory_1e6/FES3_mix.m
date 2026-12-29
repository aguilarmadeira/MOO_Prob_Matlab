function varargout = FES3_mix(varargin)
%FES3_MIX  Self-contained mixed-variable MOO adaptation of FES3.
%
% Source: FES3, n=10, m=4, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,111.157281128] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_63}, 63 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 119 values
%   x4   C [0,812530.311258] -> orig [0,1]
%   x5   D sorted nonuniform grid [0,...,1], 126 values
%   x6   K labels {k6_1,...,k6_39}, 39 levels, permuted embedding in [0,1]
%   x7   C [0,477891.434594] -> orig [0,1]
%   x8   K labels {k8_1,...,k8_104}, 104 levels, permuted embedding in [0,1]
%   x9   D sorted nonuniform grid [0,...,1], 32 values
%   x10  C [0,664.323758348] -> orig [0,1]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: not given here. See PB.pareto_note.
% Front of the continuous problem: not compared with this problem.
%
% Usage:
%   PB = FES3_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = FES3_mix(xcell)              % also valid; PB is memoized persistently
%   PD = FES3_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [0.571257;0.625663;0.659086;0.407651;0.239318;0.613187;0.779239;0.641039;0.636318;0.299571];   % see centre_shift
lb_orig = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; ...
];
ub_orig = [ ...
    1; 1; 1; 1; 1; 1; 1; 1; ...
    1; 1; ...
];
lb_C_work = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; ...
];
ub_C_work = [ ...
    111.157281127854; 1; 1; 812530.3112581151; 1; 1; 477891.4345942153; 1; ...
    1; 664.3237583484222; ...
];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K', 'D', 'C'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63'};
K2_embed  = [ ...
    0.001390605441260009; 0.6556438169165255; 0.3088450016353139; 0.07440228140466665; 0.06618078813635868; 0.2364881294218178; 0.5410518855815795; 0.8172587871785051; ...
    0.0002634704630996622; 0.04480612194346305; 0.0006971896905893409; 0.1614414836785427; 0.7832694897002576; 0.1130618183937028; 1; 0.1751261323979728; ...
    0.5967438551074368; 0.2044654314016381; 0.002375680077020078; 0.4390827431427035; 0.1359981432792371; 0.3706305391106876; 0.05139418191939431; 0.6257896382004752; ...
    0.5685000893391171; 0.2201371810809295; 0.08319062348127819; 0.5143927089741825; 0.02353553043612469; 4.991831821329056e-05; 0.8877788065561638; 0.2712601184413682; ...
    0.01576167577361278; 0.7501194041800153; 0.9243212683287452; 0.4634148838705524; 0.007339659522025649; 0.09255646337018761; 0.1484018176976033; 0.253526436210631; ...
    0.009737376619684391; 0.3493042939484407; 0; 0.01942204409173764; 0.6863126949409699; 0.03873895520676977; 0.328711578633453; 0.3926975955720345; ...
    0.124221274378811; 0.2896970567917954; 0.003679789248167767; 0.102510163289711; 0.8520932593630007; 0.05851518568282205; 0.02811688669806416; 0.005327153870868961; ...
    0.01253891462037421; 0.4885159424404966; 0.7178025036295156; 0.9617264251588052; 0.03318019751306259; 0.5; 0.4155126389721784; ...
];
D3_orig = [ ...
    0; 0.0001864714667209967; 0.0006493313615704726; 0.001347195567774004; 0.002261103130324057; 0.003378768173388265; 0.004691207441582805; 0.006191399943509157; ...
    0.00787361841509695; 0.009733048866642285; 0.01176555414636068; 0.0139675173704106; 0.01633573312323552; 0.01886732893288539; 0.02155970683365395; 0.02441049876298312; ...
    0.02741753178576554; 0.03057880048462444; 0.03389244469377657; 0.03735673129553805; 0.04097003915842137; 0.0447308465412127; 0.04863772045863739; 0.05268930762608302; ...
    0.05688432668915135; 0.06122156150883121; 0.06569985532166654; 0.07031810563107363; 0.07507525971414698; 0.07997031065012972; 0.08500229379381719; 0.09017028363066695; ...
    0.09547339096115033; 0.100910760370529; 0.1064815679472384; 0.1121850192187668; 0.1180203472785997; 0.1239868110816661; 0.1300836938889304; 0.1363103018444556; ...
    0.1426659626705119; 0.1491500244681993; 0.1557618546126608; 0.1625008387333306; 0.1693663797708248; 0.1763578971030892; 0.1834748257342774; 0.1907166155405762; ...
    0.1980827305678458; 0.2055726483764974; 0.2131858594295253; 0.2209218665200373; 0.2287801842350027; 0.2367603384522691; 0.2448618658681901; 0.2530843135534641; ...
    0.2614272385350139; 0.2698902074019375; 0.2784727959337459; 0.2959951789746808; 0.3049341679295026; 0.3139911648289936; 0.3231657865021527; 0.332457657124082; ...
    0.3418664079618281; 0.3513916771328168; 0.3610331093750745; 0.3707903558284916; 0.380663073826444; 0.3906509266971356; 0.4007535835740771; 0.4109707192151568; ...
    0.4213020138297979; 0.4317471529137384; 0.4423058270909928; 0.4529777319625958; 0.4637625679617496; 0.4746600402150223; 0.4856698584092726; 0.496791736663992; ...
    0.5; 0.5080253934087803; 0.5193705512656863; 0.530826936936163; 0.5423942810924035; 0.5540723182728363; 0.5658607867815744; 0.5777594285916234; ...
    0.5897679892516673; 0.6018862177962592; 0.6141138666592569; 0.6264506915903498; 0.6388964515745336; 0.6514509087544009; 0.6641138283551158; 0.6768849786119528; ...
    0.6897641307002903; 0.7027510586679435; 0.7158455393697435; 0.7290473524042576; 0.7423562800525664; 0.7557721072190065; 0.7692946213737986; 0.7829236124974834; ...
    0.7966588730270905; 0.8105001978039689; 0.8244473840232154; 0.8385002311846346; 0.8526585410451714; 0.8669221175727587; 0.8812907669015244; 0.8957642972883064; ...
    0.9103425190704263; 0.9250252446246741; 0.939812288327458; 0.9547034665160772; 0.9696985974510763; 0.9847975012796409; 1; ...
];
D5_orig = [ ...
    0; 0.0001680977794818411; 0.0005853504664669777; 0.00121445166626712; 0.002038308713233905; 0.003045846301945405; 0.00422896632865903; 0.005581339604868865; ...
    0.007097803193908699; 0.008774017445354238; 0.01060625285548796; 0.01259124892471117; 0.01472611607829784; 0.01700826487902779; 0.01943535334786223; 0.0220052467557475; ...
    0.02471598627448899; 0.02756576408751347; 0.03055290331769261; 0.03367584161750289; 0.03693311759122467; 0.04032335944013996; 0.04384527537603612; 0.0474976454581772; ...
    0.0512793145885052; 0.05518918645844859; 0.0592262182845093; 0.06338941620295654; 0.06767783121936272; 0.07209055562840257; 0.07662671983474477; 0.08128548951803888; ...
    0.08606606309470265; 0.09096766943701028; 0.09598956581629169; 0.1011310360421965; 0.1063913887741973; 0.1117699559849915; 0.1172660915583528; 0.122879170006402; ...
    0.1286085852932905; 0.1344537497540018; 0.1404140930984237; 0.1464890614920756; 0.1526781167059277; 0.158980735328652; 0.165396408035423; 0.1719246389080554; ...
    0.1785649448018494; 0.1853168547550201; 0.192179909437029; 0.1991536606325217; 0.2062376707579151; 0.2134315124079743; 0.2207347679299851; 0.2281470290233578; ...
    0.2356678963627049; 0.24329697924262; 0.2510338952425457; 0.2588782699102655; 0.2668297364626854; 0.274887935502684; 0.2913231287915738; 0.2996994388310926; ...
    0.3081811124690731; 0.3167678234804996; 0.3254592516086061; 0.3342550823676924; 0.3431550068552781; 0.3521587215730191; 0.3612659282558611; 0.3704763337089376; ...
    0.3797896496517587; 0.3892055925692693; 0.3987238835693844; 0.4083442482466356; 0.4180664165515918; 0.427890122665734; 0.4378151048814923; 0.4478411054871667; ...
    0.4579678706564755; 0.4681951503424894; 0.4785226981757251; 0.4889502713661887; 0.4994776306091678; 0.5; 0.510104539994588; 0.5208307669197598; ...
    0.531656082005347; 0.5425802590144079; 0.55360307477436; 0.5647243091017318; 0.5759437447295723; 0.5872611672373986; 0.5986763649835616; 0.6101891290399273; ...
    0.6217992531287654; 0.6335065335617526; 0.6453107691809952; 0.6572117613019863; 0.669209313658415; 0.6813032323487471; 0.6934933257845078; 0.7057794046401915; ...
    0.7181612818047345; 0.7306387723344867; 0.7432116934076229; 0.7558798642799351; 0.7686431062419512; 0.7815012425773307; 0.7944540985224853; 0.8075015012273787; ...
    0.8206432797174614; 0.8338792648566958; 0.8472092893116332; 0.8606331875165024; 0.8741507956392736; 0.8877619515486608; 0.901466494782031; 0.9152642665141866; ...
    0.9291551095269887; 0.9431388681797948; 0.9572153883806808; 0.9713845175584194; 0.9856461046351909; 1; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39'};
K6_embed  = [ ...
    1; 0.04059937688478518; 0.1664076855615778; 0.2142847958876969; 0.4022123515713952; 0.1254317052296445; 0.01191467962467751; 0.6620325092489989; ...
    0.2996858064080922; 0.2693604333590938; 0.1074331698339802; 0.7127755991365173; 0.4403443233956707; 0.820885670379074; 0.004502599795680177; 0.002257409661473449; ...
    0.7657178460704521; 0.0008530831378348473; 0.09103882707891367; 0.06288605607634637; 0.5; 0.3660794825723194; 0.6134616710990864; 0.3319145938801874; ...
    0.07620499056648354; 0.4805058100724487; 0.01724863229989811; 0.8783050300476408; 0.007692143516783529; 0.05103425890059982; 0.5670356699013791; 0; ...
    0.2409049232162137; 0.03152836072504208; 0.02376486419777764; 0.5227265548210939; 0.9380014416871523; 0.1450764030702054; 0.0001616290305783689; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44', 'k8_45', 'k8_46', 'k8_47', 'k8_48', 'k8_49', 'k8_50', ...
    'k8_51', 'k8_52', 'k8_53', 'k8_54', 'k8_55', 'k8_56', 'k8_57', 'k8_58', 'k8_59', 'k8_60', ...
    'k8_61', 'k8_62', 'k8_63', 'k8_64', 'k8_65', 'k8_66', 'k8_67', 'k8_68', 'k8_69', 'k8_70', ...
    'k8_71', 'k8_72', 'k8_73', 'k8_74', 'k8_75', 'k8_76', 'k8_77', 'k8_78', 'k8_79', 'k8_80', ...
    'k8_81', 'k8_82', 'k8_83', 'k8_84', 'k8_85', 'k8_86', 'k8_87', 'k8_88', 'k8_89', 'k8_90', ...
    'k8_91', 'k8_92', 'k8_93', 'k8_94', 'k8_95', 'k8_96', 'k8_97', 'k8_98', 'k8_99', 'k8_100', ...
    'k8_101', 'k8_102', 'k8_103', 'k8_104'};
K8_embed  = [ ...
    0.005744148398020727; 0.1161419083314356; 0.1096154867857548; 0.8236208142152271; 0.6668633764340348; 0.0477469742868462; 0.497471724436455; 0.865850322304904; ...
    0.2122930048888515; 0.6306611558396756; 0.1521337322297902; 0.6130006672623584; 0.1370568334738982; 0.03673894626398726; 0.3562625623754169; 0.06047148151290486; ...
    0.0246039646673244; 0.1228895500512616; 0.5785540078281004; 0.01145720329131715; 0.0002061966817395395; 0.06994232447176567; 0.00466157960601251; 0.2218508594405832; ...
    0; 0.0802262814064332; 0.4234368518707239; 0.01325159248776261; 0.144480573461931; 0.2844344950673987; 0.09134216321416441; 0.07498147288393417; ...
    0.68540784961463; 0.8029666526904534; 0.3823212861245524; 0.7826178286312955; 0.1939093209151658; 0.529048734408999; 0.4670223801332506; 0.2316551318300356; ...
    0.002170734104315858; 0.2520100411478541; 0.01520003797465699; 0.03031779700736718; 0.000411277205425082; 0.1681362096609147; 0.001088312610921773; 0.05603491608716679; ...
    0.2733717680615164; 0.006960728686057599; 0.2029797661134726; 0.5956320829372783; 0.08567908078170938; 0.0438904401289919; 0.7428309704978747; 0.009813178133590466; ...
    1.476354529123654e-05; 0.90931661744763; 0.03343849184647765; 0.3312704644886538; 0.2417076045634582; 0.7233903039771674; 0.3436339830278154; 0.3073321395553163; ...
    0.9540298379630736; 0.7042497097305097; 0.002879868671221845; 0.3957545865270176; 0.4522168995168615; 0.4376888920985644; 0.4094592603954185; 0.008315683401868224; ...
    0.3191703929297392; 0.4821068277927952; 0.6486149337758449; 0.01730610375057571; 0.05179426470838482; 0.9768571799477533; 0.2625641866216203; 0.0651064651114016; ...
    0.1298605040596453; 0.931516733207167; 0.1033081631896442; 0.01957323680028792; 0.04022200305803815; 0.1764894180629687; 0.001575527386758402; 0.8445816084051534; ...
    0.5131185403507458; 0.2957540602260476; 0.02200477681551112; 0.0007026170285768178; 0.02737394984189644; 1; 0.5452637543046104; 0.561765036776639; ...
    0.7625730385440892; 7.792245921136212e-05; 0.5; 0.1600182919537111; 0.3691578017533576; 0.003708434909803423; 0.8874282349397875; 0.09721778402415746; ...
];
D9_orig = [ ...
    0; 0.002067992460628988; 0.007201168005970814; 0.01494057147798327; 0.02507592345595168; 0.0374709720025672; 0.05202609166449736; 0.06866341874745373; ...
    0.0873194371589969; 0.1079407591364398; 0.1304815031363527; 0.1549015574534607; 0.1811653736184959; 0.20924109554945; 0.239099911473734; 0.3040639408218611; ...
    0.3391228157812357; 0.3758715546753558; 0.4142909370070232; 0.4543629842203074; 0.4960708200101493; 0.5; 0.5393985523862285; 0.5843311732487816; ...
    0.6308544722133375; 0.6789549621424251; 0.7286198143810874; 0.7798368021009354; 0.8325942504700501; 0.8868809926082096; 0.942686330476484; 1; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
ProblemData = { ...
    [0; 111.157281127854]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 812530.3112581151]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 477891.4345942153]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [0; 664.3237583484222]; ... % x10 C
};
x_anchor = {55.57864056392701, 'k2_62', 0.5, 406265.1556290576, 0.5, 'k6_21', 238945.7172971077, 'k8_99', 0.5, 332.1618791742111};
anchors_set = [ ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], []}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'FES3_mix';
PB.problem = 'FES3';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 10; PB.n = 10; PB.nobj = 4; PB.m = 4;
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
PB.pareto_front_known = false;
PB.pareto_set_known = false;
PB.pf_type = 'unknown';
PB.pf_expression = '';
PB.ps_expression = '';
PB.ideal_point = [];
PB.nadir_point = [];
PB.reference_point_default = [];
PB.continuous_front = 'not determined';
PB.pareto_note = 'FES3_mix: Pareto front of the mixed problem not given here.';
PB.core = @(xh) FES3_orig(xh);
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
    error('FES3_mix: input must be a cell array with exactly 10 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 10, error('FES3_mix: the point must have 10 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('FES3_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('FES3_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('FES3_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('FES3_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('FES3_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('FES3_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('FES3_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = FES3_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example FES3, see the previous cited paper for the original reference.
%
%   In the above paper the number of variables was left undefined. 
%   We selected n=10 as default.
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
% - Number of variables: 10 (default)
% - Number of objectives: 4
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1]
%
%
M = 4; % Number of objectives (fixed)
% Check dimension
n = length(x);
if n ~= 10
    error('FES3 requires exactly 10 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Initialize objectives
f = zeros(M, 1);
% Objective functions
sum1 = 0;
sum2 = 0;
sum3 = 0;
sum4 = 0;
for i = 1:n
    sum1 = sum1 + abs(x(i) - exp((i/n)^2)/3)^0.5;
    sum2 = sum2 + abs(x(i) - sin(i-1)^2 * cos(i-1)^2)^0.5;
    sum3 = sum3 + abs(x(i) - 0.25*cos(i-1)*cos(2*(i-1)) - 0.5)^0.5;
    sum4 = sum4 + (x(i) - 0.5*sin(1000*pi*i/n) - 0.5)^2;
end
f(1) = sum1;
f(2) = sum2;
f(3) = sum3;
f(4) = sum4;
end

