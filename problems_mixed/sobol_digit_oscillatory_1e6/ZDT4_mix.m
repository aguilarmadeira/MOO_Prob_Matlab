function varargout = ZDT4_mix(varargin)
%ZDT4_MIX  Self-contained mixed-variable MOO adaptation of ZDT4.
%
% Source: ZDT4, n=10, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,249.525107079] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_79}, 79 levels, permuted embedding in [-5,5]
%   x3   D sorted nonuniform grid [-5,...,5], 122 values
%   x4   C [-3169432.05113,3169432.05113] -> orig [-5,5]
%   x5   D sorted nonuniform grid [-5,...,5], 50 values
%   x6   K labels {k6_1,...,k6_36}, 36 levels, permuted embedding in [-5,5]
%   x7   C [-1605735.89416,1605735.89416] -> orig [-5,5]
%   x8   K labels {k8_1,...,k8_34}, 34 levels, permuted embedding in [-5,5]
%   x9   D sorted nonuniform grid [-5,...,5], 78 values
%   x10  C [-4054582.99755,4054582.99755] -> orig [-5,5]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (convex). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
%
% Usage:
%   PB = ZDT4_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = ZDT4_mix(xcell)              % also valid; PB is memoized persistently
%   PD = ZDT4_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [NaN;0.568325;0.361437;0.557674;0.257571;0.316033;0.385522;0.536961;0.709134;0.484999];   % see centre_shift
lb_orig = [ ...
    0; -5; -5; -5; -5; -5; -5; -5; ...
    -5; -5; ...
];
ub_orig = [ ...
    1; 5; 5; 5; 5; 5; 5; 5; ...
    5; 5; ...
];
lb_C_work = [ ...
    0; -5; -5; -3169432.051128389; -5; -5; -1605735.894162953; -5; ...
    -5; -4054582.99755119; ...
];
ub_C_work = [ ...
    249.5251070791037; 5; 5; 3169432.051128389; 5; 5; 1605735.894162953; 5; ...
    5; 4054582.99755119; ...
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
    'k2_71', 'k2_72', 'k2_73', 'k2_74', 'k2_75', 'k2_76', 'k2_77', 'k2_78', 'k2_79'};
K2_embed  = [ ...
    -3.330228318720605; 0.9894959037191944; 2.194396084402195; -0.8626908171406722; -4.662726984319335; 0.3276532918621742; 2.979818077037905; -4.776714299126953; ...
    -3.636916833604257; -4.618543567205572; -4.069474779566367; -4.999712278077476; -3.436496148597672; -3.990598455612606; 1.943084966914098; -4.969295060247064; ...
    4.695064304174331; -4.888054163973606; -2.184265192148965; -4.216126491345565; -4.144633516867462; -2.605045610566719; -4.95769527051523; -0.4853486355865035; ...
    4.395622841132337; -0.289439270733868; -4.991984752584774; -4.284006650025273; -2.32894404126945; 3.252222801797039; -2.986660877250174; -1.393039584602278; ...
    -2.863739503335303; -4.571156076323619; -1.044193492312236; -4.837938356384784; -1.560455251873609; -3.907953782982315; -3.219862350876528; -4.995981500072116; ...
    2.450934941138824; 1.22020776547205; 3.813107770530868; -3.821491005342174; -4.703771413828335; -4.520501351393263; -2.469190959833994; -4.409146335140351; ...
    0.543251172974017; -4.864344627241504; 0.7638544891377901; -2.736548200888512; -2.035115275199409; 2.71273215457186; -5; -4.998481394588508; ...
    -4.808754169613856; -0.6764209048276539; -4.909151994335928; 4.101646956939311; 1.696970699848848; -4.466518013105027; -3.731161320600545; 1.456022116492059; ...
    3.529976168847437; -4.741744032895316; -1.881455660434147; -1.22096444259025; 0; -1.723248207987495; -4.943875178058207; -4.348328130501375; ...
    -4.927727520676441; -4.986306925723313; -4.978790230222867; 0.1170278595301335; -3.53871051253225; 5; -0.08865844185651639; ...
];
D3_orig = [ ...
    -5; -4.998217677320348; -4.993793591949014; -4.987123299577178; -4.978388031900671; -4.967705219191913; -4.955160724774065; -4.940821656352256; ...
    -4.924742755988765; -4.906970036530383; -4.887543041503979; -4.866496341636184; -4.84386057477709; -4.819663196451093; -4.793929038410098; -4.766680734956704; ...
    -4.737939055335621; -4.707723167631572; -4.676050851592428; -4.642938672620975; -4.60840212573888; -4.572455755980434; -4.535113260037146; -4.496387572809453; ...
    -4.456290941677853; -4.414834990684239; -4.372030776349908; -4.327888836505121; -4.282419233235747; -4.23563159084374; -4.187535129554886; -4.138138695578146; ...
    -4.087450788018043; -4.035479583058932; -3.982232955773033; -3.927718499849617; -3.871943545497952; -3.814915175739696; -3.756640241275711; -3.697125374086724; ...
    -3.636376999905667; -3.574401349681517; -3.511204470139004; -3.446792233525575; -3.381170346625753; -3.314344359113564; -3.246319671305363; -3.177101541368343; ...
    -3.106695092033798; -3.035105316858893; -2.96233708607593; -2.888395152064116; -2.813284154475127; -2.737008625040709; -2.659572992087678; -2.580981584783281; ...
    -2.501238637131658; -2.420348291740224; -2.338314603373021; -2.255141542306637; -2.085392779610469; -1.998824623809691; -1.911132192507226; -1.822319077894693; ...
    -1.732388804377818; -1.641344830885363; -1.54919055306538; -1.45592930537593; -1.361564363076797; -1.266098944128285; -1.16953621100269; -1.071879272413656; ...
    -0.973131184968218; -0.8732949547460143; -0.7723735388098341; -0.6703698466513508; -0.5672867415756428; -0.4631270420278835; -0.3578935228652922; -0.2515889165773117; ...
    -0.1442159144567139; -0.03577716772420025; 0; 0.07372471139109305; 0.1842871486129649; 0.2959076066192834; 0.4085835840809038; 0.5223126147365154; ...
    0.637092266501682; 0.7529201406104438; 0.8697938707879036; 0.9877111224523922; 1.106669591945792; 1.226667005790778; 1.347701119973705; 1.469769719252035; ...
    1.592870616485174; 1.717001651987736; 1.842160692904202; 1.968345632604117; 2.095554390096883; 2.223784909465392; 2.353035159317642; 2.483303132255661; ...
    2.614586844360954; 2.746884334695893; 2.880193664820324; 3.014512918322845; 3.149840200366139; 3.286173637245852; 3.423511375962452; 3.561851583805591; ...
    3.701192447950502; 3.84153217506597; 3.982868990933429; 4.12520114007682; 4.268526885402736; 4.412844507850593; 4.558152306052351; 4.704448596001514; ...
    4.851731710731062; 5; ...
];
D5_orig = [ ...
    -5; -4.990929169410734; -4.968413533283803; -4.934466205576791; -4.890009534430721; -4.83564116140586; -4.771798073399771; -4.698821803756214; ...
    -4.616990952965846; -4.526539695649753; -4.427669281916699; -4.320555653647576; -4.205354737011641; -4.082206262268379; -3.951236606429846; -3.812560962960581; ...
    -3.666285033427622; -3.512506370564401; -3.351315461398151; -3.182796612751672; -3.007028683923626; -2.824085699412205; -2.634037366218121; -2.43694951433496; ...
    -2.021901406032062; -1.804056578512326; -1.579403622689675; -1.347993747852589; -1.109875935262188; -0.8650971097021047; -0.6137022924604256; -0.3557347382957801; ...
    -0.09123605851906369; 0; 0.179753668018229; 0.4571957945156582; 0.7410530151098005; 1.031289281956891; 1.327869729570627; 1.630760605603971; ...
    1.939929207373221; 2.255343823514764; 2.576973680243188; 2.904788891745821; 3.238760414305585; 3.578860003792792; 3.925060176208422; 4.277334170997639; ...
    4.63565591688374; 5; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36'};
K6_embed  = [ ...
    -4.378302475702458; -2.065304805418679; 0; 4.327947529122463; -4.906294581640932; -2.972827501243469; -3.890968250951766; -4.071673519026187; ...
    -0.5404327815435161; 3.683006962557489; -4.945149489653036; -0.9566282387788094; -3.471995434251864; -4.233924304619589; -0.100263458300363; 1.907608335269508; ...
    5; -2.691949346291945; -1.349238179907547; -2.389590248435655; -4.505419836771704; -4.854855797163867; 3.06485644880707; -4.615922632557556; ...
    -4.972500315903541; -5; -1.718660794325881; 0.3642588643595834; -4.710497270749003; 2.473168228357525; -4.998031040906053; 0.8535046646697788; ...
    1.367836273469187; -4.789877775647699; -3.691252951408337; -4.989607771598195; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34'};
K8_embed  = [ ...
    0.642902928476369; -4.988031532801231; -0.3433507785300014; -4.892081834365513; 5; -4.557667788245884; 0; -5; ...
    -3.930869818512291; 4.288091652562319; -1.993656963744417; 1.741333607022341; -4.997732399498886; -3.492749050835512; -3.722756121432868; -1.620185602480575; ...
    1.177881565097349; 2.955318203769981; -4.83284108435935; 3.606659260533844; -0.7955097400760813; -4.968329307790444; -4.43040450691678; -4.758007536722725; ...
    -4.117729953823772; -2.341876306605835; 2.333676341535037; -4.284006650025273; 0.1359710267270859; -4.936830051405592; -1.22096444259025; -2.665356589603093; ...
    -2.964627250905385; -4.666587012426249; ...
];
D9_orig = [ ...
    -5; -4.995979160898204; -4.985998625020033; -4.970950748058539; -4.951244380497079; -4.927144439702452; -4.898844629436119; -4.866496341636184; ...
    -4.830223071911523; -4.790128623156903; -4.746302203774862; -4.698821803756214; -4.64775654070074; -4.59316835302582; -4.535113260037146; -4.473642323694471; ...
    -4.408802398471562; -4.340636726697905; -4.269185418678035; -4.194485845209068; -4.116572962356882; -4.035479583058932; -3.951236606429846; -3.863873213018159; ...
    -3.773417032358612; -3.679894287762338; -3.583329922239749; -3.48374770865782; -3.381170346625753; -3.275619548132105; -3.167116113587933; -3.055679999639297; ...
    -2.941330379880403; -2.824085699412205; -2.70396372404034; -2.580981584783281; -2.455155818260566; -2.326502403447697; -2.060773955010136; -1.923728378995029; ...
    -1.783914123907885; -1.641344830885363; -1.496033747451273; -1.347993747852589; -1.197237351902127; -1.04377674246857; -0.887623781738542; -0.728790026361434; ...
    -0.5672867415756428; -0.403124914404291; -0.2363152659992469; -0.06686826320419748; 0; 0.1052058705996455; 0.2798971453078956; 0.4571957945156582; ...
    0.637092266501682; 0.8195772157316004; 1.004641494841685; 1.192276147068094; 1.382472399089658; 1.575221654255055; 1.770515486167723; 1.968345632604117; ...
    2.16870398974293; 2.371582606684736; 2.576973680243188; 2.784869549990329; 2.995262693540067; 3.208145722054924; 3.423511375962452; 3.641352520868626; ...
    3.861662143656513; 4.084433348759323; 4.309659354597766; 4.537333490172358; 4.767449191801887; 5; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
ProblemData = { ...
    [0; 249.5251070791037]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [-3169432.051128389; 3169432.051128389]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [-1605735.894162953; 1605735.894162953]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [-4054582.99755119; 4054582.99755119]; ... % x10 C
};
x_anchor = {124.7625535395519, 'k2_69', 0, 0, 0, 'k6_3', 0, 'k8_7', 0, 0};
anchors_set = [ ...
    0.5 0 1 0 0.25 0.75 1; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], []}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'ZDT4_mix';
PB.problem = 'ZDT4';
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
PB.pf_type = 'convex';
PB.pf_expression = 'f2 = 1 - sqrt(f1), f1 in [0,1]';
PB.ps_expression = 'x1 in [0,1], x_i = 0 for i = 2..n';
PB.ideal_point = [0;0];
PB.nadir_point = [1;1];
PB.reference_point_default = [1.1;1.1];
PB.continuous_front = 'whole';
PB.pareto_note = 'ZDT4_mix: The front of the continuous problem is wholly in this one, so it is also its front. Same PF as ZDT1; multimodal landscape (21^9 local fronts). Ref: Zitzler et al. (2000).';
PB.core = @(xh) ZDT4_orig(xh);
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
    error('ZDT4_mix: input must be a cell array with exactly 10 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 10, error('ZDT4_mix: the point must have 10 numbers.'); end
xr = cell(1, 10);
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
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('ZDT4_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('ZDT4_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('ZDT4_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('ZDT4_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('ZDT4_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('ZDT4_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('ZDT4_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = ZDT4_orig(x)
% ZDT4 function
%
%   As described by E. Zitzler, K. Deb, and L. Thiele in "Comparison of
%   Multiobjective Evolutionary Algorithms: Empirical Results", Evolutionary 
%   Computation 8(2): 173-195, 2000
%
%   Example T4.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a m-dimensional vector, where m = 10
%
%   Problem characteristics:
%   m = 10 variables; 2 objectives.
%   Variable x1 in [0,1]; variables x2..x10 in [-5,5].
%   Bounds: x1 in [0,1], x2 in [-5,5], x3 in [-5,5], x4 in [-5,5], x5 in [-5,5], x6 in [-5,5], x7 in [-5,5], x8 in [-5,5], x9 in [-5,5], x10 in [-5,5]
%
%   Output: f is a 2-dimensional vector with the function values
%          handled by the optimization algorithm)
% Parameters
m = 10;
pi = 4*atan(1);
% Objective function 1
f1 = x(1);
% Calculate g(x) - Multimodal with many local optima
gx = 1 + 10*(m-1) + sum(x(2:m).^2 - 10*cos(4*pi*x(2:m)));
% Calculate h - Similar to ZDT1
h = 1 - sqrt(f1/gx);
% Objective function 2
f2 = gx * h;
% Vector of objective functions
f = [f1; f2];
% Note that this problem has different bounds:
% 0 <= x(1) <= 1
% -5 <= x(i) <= 5 for i=2,...,m
end

