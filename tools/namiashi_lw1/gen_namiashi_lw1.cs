using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Globalization;

// Generates namiashi_lw1 model (.misa / URDF / MJCF / meshes) from CAD-derived data.
// usage: gen <scratch> <outdir> <articara_fixture_dir>
class Part {
  public string name; public double m; public double[] c; public double[,] I; public string note;
  public Part(string n,double m_,double[] c_,double[,] I_,string note_=""){name=n;m=m_;c=c_;I=I_;note=note_;}
}
class Link { public string name; public List<Part> parts=new List<Part>(); public double m; public double[] c; public double[,] I; }

class G {
  static CultureInfo inv=CultureInfo.InvariantCulture;
  static string F(double v){ if(Math.Abs(v)<1e-15) v=0; string s=v.ToString("0.0########",inv); return s; }
  static string F3(double[] v){ return "["+F(v[0])+", "+F(v[1])+", "+F(v[2])+"]"; }
  static double[,] Z(){ return new double[3,3]; }
  static double[,] T6(double xx,double yy,double zz,double xy,double xz,double yz){ var t=new double[3,3]; t[0,0]=xx;t[1,1]=yy;t[2,2]=zz;t[0,1]=t[1,0]=xy;t[0,2]=t[2,0]=xz;t[1,2]=t[2,1]=yz; return t; }
  static double[,] Rot(double[,] A,double[,] I){ var r=new double[3,3]; for(int i=0;i<3;i++)for(int j=0;j<3;j++){double s=0;for(int k=0;k<3;k++)for(int l=0;l<3;l++)s+=A[i,k]*I[k,l]*A[j,l];r[i,j]=s;} return r; }
  static double[] Mv(double[,] A,double[] v){ return new[]{A[0,0]*v[0]+A[0,1]*v[1]+A[0,2]*v[2],A[1,0]*v[0]+A[1,1]*v[1]+A[1,2]*v[2],A[2,0]*v[0]+A[2,1]*v[1]+A[2,2]*v[2]}; }
  static double[,] Sc(double[,] I,double f){ var r=new double[3,3]; for(int i=0;i<3;i++)for(int j=0;j<3;j++) r[i,j]=I[i,j]*f; return r; }
  static double[] mm(double x,double y,double z){ return new[]{x/1000,y/1000,z/1000}; }
  // mirror y (left/right) or x (front/rear): diag(+-1)
  static Part Mir(Part p,int axis){ var d=new double[]{1,1,1}; d[axis]=-1; var c=new[]{p.c[0]*d[0],p.c[1]*d[1],p.c[2]*d[2]}; var I=new double[3,3]; for(int i=0;i<3;i++)for(int j=0;j<3;j++) I[i,j]=p.I[i,j]*d[i]*d[j]; return new Part(p.name,p.m,c,I,p.note); }
  static void Combine(Link L){ double m=0; double[] c=new double[3]; foreach(var p in L.parts){ m+=p.m; for(int k=0;k<3;k++) c[k]+=p.m*p.c[k]; } for(int k=0;k<3;k++) c[k]/=m;
    var I=new double[3,3]; foreach(var p in L.parts){ double[] d={p.c[0]-c[0],p.c[1]-c[1],p.c[2]-c[2]}; double dd=d[0]*d[0]+d[1]*d[1]+d[2]*d[2]; for(int i=0;i<3;i++)for(int j=0;j<3;j++) I[i,j]+=p.I[i,j]+p.m*((i==j?dd:0)-d[i]*d[j]); }
    L.m=m; L.c=c; L.I=I; }
  static double[,] Ring(double m,double ri,double ro,double h,int axis){ double a=m/2*(ri*ri+ro*ro), p=m/12*(3*(ri*ri+ro*ro)+h*h); var t=new double[3,3]; for(int i=0;i<3;i++) t[i,i]=(i==axis?a:p); return t; }

  const double CONN_F=34.5/23.0; const double LEG_LW1_TARGET=0.646; const double LEG_LW1_BASE=0.613458; const double CABLE=LEG_LW1_TARGET-LEG_LW1_BASE-(CONN_F-1)*0.023023;
  static Dictionary<string,string[]> sw=new Dictionary<string,string[]>();
  static Part SW(string comp,double[] origin_mm,string label){ var f=sw[comp]; double m=double.Parse(f[3],inv); var c=f[4].Split(',').Select(s=>double.Parse(s,inv)).ToArray(); var i=f[5].Split(',').Select(s=>double.Parse(s,inv)).ToArray();
    return new Part(label,m,mm(c[0]-origin_mm[0],c[1]-origin_mm[1],c[2]-origin_mm[2]),T6(i[0],i[1],i[2],i[3],i[4],i[5]),"SolidWorks v7: "+comp); }

  // thigh STEP (s,n,zt) mm -> URDF thigh frame (m): x=n, y=-(zt-ZT0), z=-s
  const double ZT0=14.13; const double KS=152.26; const double CD=31.875; const double CR=20.0; const double ZCOFF=5.2;
  static double[,] A=new double[,]{{0,1,0},{0,0,-1},{-1,0,0}};
  static double[] Th(double s,double n,double z){ return mm(n,-(z-ZT0),-s); }
  // calf STEP (xc,yc,zc) -> URDF calf frame: x=xc, y=-(zc+ZCOFF-ZT0), z=yc
  static double[,] B=new double[,]{{1,0,0},{0,0,-1},{0,1,0}};
  static double[] Cf(double x,double y,double z){ return mm(x,-(z+ZCOFF-ZT0),y); }

  static void Main(string[] a){ try { Main2(a); } catch(Exception ex){ File.WriteAllText(Path.Combine(a[0],"gen_err.txt"), ex.GetType().FullName+"\n"+ex.Message+"\n"+ex.StackTrace, Encoding.UTF8); Console.WriteLine("ERR see gen_err.txt"); } }
  static void Main2(string[] a){
    string scr=a[0], outd=a[1], fix=a[2];
    foreach(var line in File.ReadAllLines(Path.Combine(scr,"v7_mass_t.txt"),Encoding.UTF8)){ if(!line.StartsWith("C|")) continue; var f=line.Split('|'); sw[f[1]]=f; }
    var log=new StringBuilder();
    // ---------------- trunk ----------------
    var trunkO=new[]{55.45,0.0,29.0};
    var trunk=new Link{name="trunk"};
    double cadBody=0;
    foreach(var kv in sw){ var f=kv.Value; bool hid=f[f.Length-1]=="hid=True"; string n=kv.Key;
      bool inTrunk=n.StartsWith("trunk^"); bool extra=n=="handle_v1_0_link-2"||n=="hip_roll_joint_limiter_v1_1_link-1";
      if(!(inTrunk||extra)||hid) continue; if(n.Contains("GIM4305_rotor")) continue;
      var p=SW(n,trunkO,n); trunk.parts.Add(p); if(!n.Contains("MG4005-i10_link-2")||!inTrunk) cadBody+=p.m; else {} }
    double rollStators=trunk.parts.Where(p=>p.name.Contains("/MG4005-i10_link-2")).Sum(p=>p.m);
    cadBody=trunk.parts.Sum(p=>p.m)-rollStators;
    // measured robot (articara rescale_mass.py): total 3.3 kg, old legs 0.600 kg each incl. their 3 motors -> body (frame+electronics+battery+arm) 0.900 kg
    const double ARM=0.04805; const double BODY_MEAS=0.754; /* takara 2026-11-22: 3290 g robot - 4 x 634 g measured belt legs (incl. cables, 3 motors, TPU toe) = body incl. arm */ double bodyTarget=BODY_MEAS-ARM; double lump=bodyTarget-cadBody;
    var bat=SW("trunk^eV_2025_v1_6_link_v7-1/battery_reference_size_link-1",trunkO,"battery+cables (remainder to measured body mass)");
    trunk.parts.Add(new Part(bat.name,lump,bat.c,Sc(bat.I,lump/bat.m),"remainder: measured body incl. arm 0.754 kg (3290 g - 4 x 634 g belt legs) minus arm and CAD body parts; placed at battery_reference_size COM"));
    Combine(trunk);
    log.AppendLine(string.Format(inv,"trunk CAD visible body parts (no roll motors) = {0:F4} kg, roll stators = {1:F4} kg, battery/cable remainder = {2:F4} kg, trunk total = {3:F4} kg",cadBody,rollStators,lump,trunk.m));

    // ---------------- FR hip ----------------
    var hipO=new[]{203.45,-34.0,29.0};
    var hip=new Link{name="FR_hip"};
    var rpc=SW("roll_pitch_connector_v1_5_link-9",hipO,"roll_pitch_connector_v1_5 (PA-GF, CAD 12.5 g x 1.5)"); rpc.m*=CONN_F; rpc.I=Sc(rpc.I,CONN_F); rpc.note+=" ; scaled: CAD 23 g for both hip connectors vs printed estimate 32-37 g"; hip.parts.Add(rpc);
    hip.parts.Add(new Part("motor cables (hip share)",CABLE/2,SW("MG4005-i10_link-22/MG4005-i10_link-2",hipO,"").c,Z(),"ESTIMATE: leg total set to 646 g (lightening thread); remainder after connectors"));
    hip.parts.Add(SW("MG4005-i10_link-22/MG4005-i10_link-2",hipO,"MG4005-i10 stator (hip pitch)"));
    hip.parts.Add(SW("trunk^eV_2025_v1_6_link_v7-1/MG4005-i10_link-3/GIM4305_rotor_link-1",hipO,"MG4005-i10 rotor (hip roll output)"));
    Combine(hip);

    // ---------------- FR thigh ----------------
    var thO=new[]{203.45,-109.13,29.0};
    var th=new Link{name="FR_thigh"};
    th.parts.Add(SW("MG4005-i10_link-22/GIM4305_rotor_link-1",thO,"MG4005-i10 rotor (hip pitch output)"));
    var ppc=SW("pitch_pitch_connector_v1_4_link-10",thO,"pitch_pitch_connector_v1_4 (PA-GF, CAD 10.5 g x 1.5)"); ppc.m*=CONN_F; ppc.I=Sc(ppc.I,CONN_F); th.parts.Add(ppc);
    th.parts.Add(new Part("motor cable (thigh share)",CABLE/2,SW("MG4005-i10_link-24/MG4005-i10_link-2",thO,"").c,Z(),"ESTIMATE"));
    th.parts.Add(SW("MG4005-i10_link-24/MG4005-i10_link-2",thO,"MG4005-i10 stator (knee motor)"));
    th.parts.Add(SW("MG4005-i10_link-24/GIM4305_rotor_link-1",thO,"MG4005-i10 rotor (knee motor)"));
    // LW1 k1 thigh plastic: mass 44.6 g (slicer, README), split by CAD volume; inertia from STEP tessellation
    double vin=34.1658, vout=18.0218, mth=0.0446; double min_=mth*vin/(vin+vout), mout=mth*vout/(vin+vout);
    var Iin=T6(1.19454E-005,1.31358E-004,1.42366E-004,4.88694E-006,-6.72807E-007,1.81656E-007);
    var Iout=T6(5.49651E-006,4.45879E-005,4.94180E-005,3.02470E-006,-1.26989E-007,-1.23264E-007);
    th.parts.Add(new Part("lw_thigh_inner_k_R (ASA)",min_,Th(51.774,-5.628,3.529),Rot(A,Sc(Iin,min_/(vin*1e-3))),"STEP tess, scaled to 44.6 g total"));
    th.parts.Add(new Part("lw_thigh_outer_k_R (ASA)",mout,Th(92.976,-5.096,23.483),Rot(A,Sc(Iout,mout/(vout*1e-3))),"STEP tess, scaled to 44.6 g total"));
    // machined parts (A7075 2.81 g/cm3, STEP volumes)
    double mg=4.0232*2.81e-3; th.parts.Add(new Part("knee_gear_33T_integrated_shaft_v13b (R)",mg,Th(CD,0,12.004),Rot(A,Sc(T6(2.27046E-007,4.85531E-007,6.46136E-007,-7.29895E-008,-8.00611E-009,-9.73365E-009),mg/(4.0232e-3))),"STEP; COM placed on gear axis (crank offset 5.7 mm ignored)"));
    double mp=3.5710*2.81e-3; th.parts.Add(new Part("knee_pinion_18T_motor_onepiece_v14c",mp,Th(0,0,6.865),Rot(A,Sc(T6(2.81120E-007,2.81123E-007,3.83369E-007,0,0,0),mp/(3.5710e-3))),"STEP"));
    double mrod=2.7524*2.81e-3;
    double phi0=(-8.0-180.0)*Math.PI/180; double pgx=CD+CR*Math.Cos(phi0), pgy=CR*Math.Sin(phi0);
    th.parts.Add(new Part("knee_rod_120p4 (half, gear end)",mrod/2,Th(pgx,pgy,16.65),Z(),"rod split half/half between pins"));
    th.parts.Add(new Part("MF128ZZ (gear end)",0.0016,Th(pgx,pgy,16.65),Ring(0.0016,0.004,0.006,0.0035,1),"CAD 128zz_link 1.6 g"));
    th.parts.Add(new Part("6704ZZ x2",2*0.0072,Th(KS,0,13.5),Ring(2*0.0072,0.010,0.0135,0.0218,1),"CAD 6704H_20_27_4 7.2 g each, at z 2.6/24.4"));
    th.parts.Add(new Part("MR125ZZ x2",2*0.0020,Th(CD,0,13.5),Ring(2*0.0020,0.0025,0.006,0.020,1),"ESTIMATE 2.0 g each (no CAD)"));
    th.parts.Add(new Part("fasteners (inserts M2.5 x5, M2.5x8 x5, M2x4 x2, washers)",0.0030,Th(90,0,14),Z(),"ESTIMATE 3.0 g"));
    Combine(th);

    // ---------------- FR calf ----------------
    var cf=new Link{name="FR_calf"};
    double mc=0.0254; var Ic=T6(1.45062E-004,5.32251E-006,1.46599E-004,-2.18743E-007,5.61780E-009,6.66813E-007);
    cf.parts.Add(new Part("knee_pitch_calf_c12_1_R (ASA)",mc,Cf(0.041,-62.540,8.149),Rot(B,Sc(Ic,mc/(65.9504e-3))),"25.4 g body w/o support (slicer, README); inertia = solid STEP scaled"));
    double pcx=CR*Math.Cos(phi0), pcy=pgy; // calf pin relative to knee in thigh coords
    var pinC=mm(pcy,-(16.65-ZT0),-pcx);
    cf.parts.Add(new Part("knee_rod_120p4 (half, calf end)",mrod/2,pinC,Z(),""));
    cf.parts.Add(new Part("MF128ZZ (calf end)",0.0016,pinC,Ring(0.0016,0.004,0.006,0.0035,1),""));
    cf.parts.Add(new Part("knee_rod_pin2 + washer",0.3004*2.81e-3+0.00014,pinC,Z(),"STEP"));
    cf.parts.Add(new Part("screws M3x6 x2, M3x5, washers",0.0015,pinC,Z(),"ESTIMATE 1.5 g"));
    Combine(cf);
    // foot = toe_v1_0 (CAD 5.28 g), frame 152.8 mm below knee (same as existing model)
    var ft=new Link{name="FR_foot"}; ft.parts.Add(new Part("toe_v1_0",0.0052769,mm(0,0,-5.626),T6(4.32287E-007,5.18854E-007,5.28793E-007,0,0,0),"SolidWorks part")); Combine(ft);

    // ---------------- assemble legs ----------------
    var legs=new Dictionary<string,Link[]>();
    foreach(var L in new[]{"FR","FL","RR","RL"}){ bool left=L[1]=='L', rear=L[0]=='R';
      Func<Link,string,bool,Link> mk=(src,suffix,mx)=>{ var r=new Link{name=L+"_"+suffix}; foreach(var p in src.parts){ var q=p; if(mx) q=Mir(q,0); if(left) q=Mir(q,1); r.parts.Add(q);} Combine(r); return r; };
      legs[L]=new[]{ mk(hip,"hip",rear), mk(th,"thigh",false), mk(cf,"calf",false), mk(ft,"foot",false) }; }

    double legMass=legs["FR"].Sum(l=>l.m)+0.133; // incl. roll stator (in trunk link)
    double total=trunk.m+ARM+legs.Values.Sum(ls=>ls.Sum(l=>l.m));
    log.AppendLine(string.Format(inv,"per leg incl. roll stator: {0:F4} kg (hip {1:F4}, thigh {2:F4}, calf {3:F4}, foot {4:F4})",legMass,legs["FR"][0].m,legs["FR"][1].m,legs["FR"][2].m,legs["FR"][3].m));
    log.AppendLine(string.Format(inv,"robot total = {0:F4} kg (trunk {1:F4} + arm {2:F4} + legs)",total,trunk.m,ARM));
    foreach(var l in new[]{trunk,legs["FR"][0],legs["FR"][1],legs["FR"][2]}){ log.AppendLine("  "+l.name+": m="+F(l.m)+" com="+F3(l.c)+" I=["+F(l.I[0,0])+","+F(l.I[1,1])+","+F(l.I[2,2])+","+F(l.I[0,1])+","+F(l.I[0,2])+","+F(l.I[1,2])+"]");
      foreach(var p in l.parts) if(!p.name.StartsWith("trunk^")) log.AppendLine(string.Format(inv,"      {0,-60} {1,8:F2} g  c={2}  {3}",p.name,p.m*1000,F3(p.c.Select(v=>Math.Round(v*1000,2)).ToArray()),p.note)); }

    Directory.CreateDirectory(outd); Directory.CreateDirectory(Path.Combine(outd,"meshes")); Directory.CreateDirectory(Path.Combine(outd,"urdf")); Directory.CreateDirectory(Path.Combine(outd,"mjcf"));
    foreach(var mname in new[]{"trunk.stl","hip.stl","arm.stl"}) File.Copy(Path.Combine(fix,"meshes",mname),Path.Combine(outd,"meshes",mname),true);
    // meshes
    StlX(Path.Combine(scr,"lw1k","lw_thigh_inner_k_R.stl"),Path.Combine(scr,"lw1k","lw_thigh_outer_k_R.stl"),Path.Combine(outd,"meshes","thigh_lw1k_R.stl"),Path.Combine(outd,"meshes","thigh_lw1k_L.stl"),true);
    StlX(Path.Combine(scr,"lw1k","calf_c12_1_R.stl"),null,Path.Combine(outd,"meshes","calf_c12_1_R.stl"),Path.Combine(outd,"meshes","calf_c12_1_L.stl"),false);

    // ---------------- joint / leg geometry ----------------
    var J=new List<object[]>(); // name,type,parent,child,xyz,axis,lower,upper,effort,vel,armature,damping
    double hipX=0.148, hipY=0.034, thY=(109.13-34.0)/1000.0, knee=-KS/1000, foot=-0.1528;
    double KR=33.0/18.0; double kneeLo=-(180-25)*Math.PI/180, kneeHi=-(180-139)*Math.PI/180;
    J.Add(new object[]{"arm_pitch_joint","revolute","trunk","arm",new[]{0.097,0,0.066},new[]{0.0,1,0},-2.3,0.85,6.865,8.727,0.0014,0.1});
    foreach(var L in new[]{"RL","FL","RR","FR"}){ double sx=L[0]=='F'?1:-1, sy=L[1]=='L'?1:-1;
      double lo=sy>0?-0.785:-1.05, hi=sy>0?1.05:0.785;
      J.Add(new object[]{L+"_hip_joint","revolute","trunk",L+"_hip",new[]{sx*hipX,sy*hipY,0},new[]{1.0,0,0},lo,hi,1.5,33.5,0.0014,0.1});
      J.Add(new object[]{L+"_thigh_joint","revolute",L+"_hip",L+"_thigh",new[]{0,sy*thY,0},new[]{0.0,1,0},-2.62,2.62,1.5,33.5,0.0014,0.1});
      J.Add(new object[]{L+"_calf_joint","revolute",L+"_thigh",L+"_calf",new[]{0,0,knee},new[]{0.0,1,0},kneeLo,kneeHi,1.5*KR,33.5/KR,0.0014*KR*KR,0.1});
      J.Add(new object[]{L+"_foot_fixed","fixed",L+"_calf",L+"_foot",new[]{0,0,foot},new[]{1.0,0,0},0.0,0.0,0.0,0.0,0.0,0.0}); }

    var links=new List<Link>(); links.Add(trunk); foreach(var L in new[]{"RL","FL","RR","FR"}) links.AddRange(legs[L]);
    File.WriteAllText(Path.Combine(outd,"namiashi_lw1.misa"),Misa(links,J,trunk),new UTF8Encoding(false));
    File.WriteAllText(Path.Combine(outd,"urdf","namiashi_lw1.urdf"),Urdf(links,J),new UTF8Encoding(false));
    File.WriteAllText(Path.Combine(outd,"mjcf","namiashi_lw1.xml"),Mjcf(links,J,trunk),new UTF8Encoding(false));
    File.WriteAllText(Path.Combine(outd,"mass_budget.txt"),log.ToString(),new UTF8Encoding(false));
    Console.Write(log.ToString());
  }

  // ---------------- visual / collision spec per link ----------------
  static string VisMesh(string link){ string L=link.Substring(0,2); bool left=L[1]=='L';
    if(link.EndsWith("_thigh")) return left?"meshes/thigh_lw1k_L.stl":"meshes/thigh_lw1k_R.stl";
    if(link.EndsWith("_calf")) return left?"meshes/calf_c12_1_L.stl":"meshes/calf_c12_1_R.stl"; return null; }
  // old hip visual rpy (from articara fixture namiashi.misa)
  static double[] HipRpy(string L){ switch(L){ case "RL": return new[]{3.141590118408203,0,-3.1315951347351074}; case "FL": return new[]{0.0,0,0}; case "RR": return new[]{0.0,0,3.141590118408203}; default: return new[]{3.141590118408203,0,0}; } }

  static string Misa(List<Link> links,List<object[]> J,Link trunk){
    var s=new StringBuilder();
    s.AppendLine("schema = \"misarta/1\"");
    s.AppendLine("# namiashi with LW1 legs (thigh k1_6704 + calf c12.1, knee 18T/33T gear + parallel link). Generated 2026-11-22.");
    s.AppendLine("# Mass/inertia: SolidWorks v7 assembly (trunk, motors), LW1/c12.1/CNC STEP geometry scaled to slicer masses. See README.md / mass_budget.txt.");
    s.AppendLine(); s.AppendLine("[robot]"); s.AppendLine("name = \"namiashi_lw1\""); s.AppendLine("root = \"trunk\""); s.AppendLine();
    foreach(var m in new[]{Tuple.Create("gold","[0.8117647, 0.6784314, 0.3019608, 1.0]"),Tuple.Create("white_black","[0.4941176, 0.4941176, 0.4941176, 1.0]"),Tuple.Create("white_blue","[0.4627451, 0.8, 0.9921569, 1.0]"),Tuple.Create("white_gray","[0.8235294, 0.8235294, 0.8235294, 1.0]"),Tuple.Create("orange","[1.0, 0.4235294, 0.0392157, 1.0]")}){ s.AppendLine("[[material]]"); s.AppendLine("name = \""+m.Item1+"\""); s.AppendLine("color = "+m.Item2); s.AppendLine(); }
    // trunk: frame link + inertia link (same pattern as existing namiashi.misa)
    s.AppendLine("[[link]]"); s.AppendLine("name = \"trunk\""); s.AppendLine("inertial = { mass = 0.0 }"); s.AppendLine();
    s.AppendLine("[[link]]"); s.AppendLine("name = \"trunk_inertia\""); s.AppendLine("description = \"trunk mass: SolidWorks v7 visible parts + 4 hip-roll stators + battery/cable remainder to the measured body 0.754 kg incl. arm\"");
    s.AppendLine(InertialToml(trunk));
    s.AppendLine("[[link.visual]]"); s.AppendLine("material = \"white_gray\""); s.AppendLine("geom = { mesh = { file = \"meshes/trunk.stl\" } }"); s.AppendLine();
    s.AppendLine("[[link.collision]]"); s.AppendLine("origin = { xyz = [0.0, 0.0, 0.0156436], rpy = [0.0, 0.0, 0.0] }"); s.AppendLine("geom = { box = { size = [0.1987451, 0.1259047, 0.0928706] } }"); s.AppendLine();
    // arm (unchanged from existing model; CAD arm_down 48.0 g)
    s.AppendLine("[[link]]"); s.AppendLine("name = \"arm\""); s.AppendLine("inertial = { mass = 0.04805, ixx = 0.00002, iyy = 0.00034, izz = 0.00034, ixy = -0.00001, ixz = 0.00001, iyz = 0.0, origin = { xyz = [0.08315, -0.02336, 0.00765] } }");
    s.AppendLine("[[link.visual]]"); s.AppendLine("material = \"white_black\""); s.AppendLine("origin = { xyz = [0.0, 0.025, 0.0] }"); s.AppendLine("geom = { mesh = { file = \"meshes/arm.stl\" } }");
    foreach(var c in new[]{"origin = { xyz = [0.08, -0.0014, 0.038] }\ngeom = { box = { size = [0.062, 0.016, 0.024] } }","origin = { xyz = [0.125, -0.0014, 0.019], rpy = [0.0, 0.752, 0.0] }\ngeom = { box = { size = [0.0585, 0.016, 0.024] } }","origin = { xyz = [0.2, -0.0014, 0.002] }\ngeom = { box = { size = [0.1, 0.016, 0.02] } }","origin = { xyz = [0.265, -0.0014, 0.016], rpy = [1.57075, 0.0, 0.0] }\ngeom = { cylinder = { radius = 0.024, length = 0.016 } }"}){ s.AppendLine("[[link.collision]]"); s.AppendLine(c); }
    s.AppendLine();
    foreach(var l in links){ if(l.name=="trunk") continue; string L=l.name.Substring(0,2);
      s.AppendLine("[[link]]"); s.AppendLine("name = \""+l.name+"\"");
      s.AppendLine(InertialToml(l));
      if(l.name.EndsWith("_hip")){ s.AppendLine("[[link.visual]]"); s.AppendLine("material = \"gold\""); var r=HipRpy(L); s.AppendLine("origin = { rpy = "+F3(r)+" }"); s.AppendLine("geom = { mesh = { file = \"meshes/hip.stl\" } }");
        s.AppendLine("[[link.collision]]"); s.AppendLine("origin = { rpy = [1.57075, 0.0, 0.0] }"); s.AppendLine("geom = { cylinder = { radius = 0.034, length = 0.04 } }"); }
      else if(l.name.EndsWith("_thigh")){ s.AppendLine("[[link.visual]]"); s.AppendLine("material = \"white_blue\""); s.AppendLine("geom = { mesh = { file = \""+VisMesh(l.name)+"\" } }");
        s.AppendLine("[[link.collision]]"); s.AppendLine("origin = { xyz = [0.0, 0.0, -0.076] }"); s.AppendLine("geom = { box = { size = [0.06, 0.035, 0.2] } }"); }
      else if(l.name.EndsWith("_calf")){ s.AppendLine("[[link.visual]]"); s.AppendLine("material = \"white_blue\""); s.AppendLine("geom = { mesh = { file = \""+VisMesh(l.name)+"\" } }");
        s.AppendLine("[[link.collision]]"); s.AppendLine("origin = { xyz = [0.0, 0.0, -0.076] }"); s.AppendLine("geom = { box = { size = [0.02, 0.016, 0.144] } }"); }
      else if(l.name.EndsWith("_foot")){ s.AppendLine("[[link.visual]]"); s.AppendLine("material = \"white_black\""); s.AppendLine("geom = { sphere = { radius = 0.016 } }");
        s.AppendLine("[[link.collision]]"); s.AppendLine("geom = { sphere = { radius = 0.016 } }"); }
      s.AppendLine(); }
    s.AppendLine("[[joint]]"); s.AppendLine("name = \"trunk_to_trunk_inertia\""); s.AppendLine("type = \"fixed\""); s.AppendLine("parent = \"trunk\""); s.AppendLine("child = \"trunk_inertia\""); s.AppendLine("axis = [1.0, 0.0, 0.0]"); s.AppendLine();
    foreach(var j in J){ s.AppendLine("[[joint]]"); s.AppendLine("name = \""+j[0]+"\""); s.AppendLine("type = \""+j[1]+"\""); s.AppendLine("parent = \""+j[2]+"\""); s.AppendLine("child = \""+j[3]+"\""); s.AppendLine("axis = "+F3((double[])j[5])); s.AppendLine("origin = { xyz = "+F3((double[])j[4])+" }");
      if((string)j[1]!="fixed"){ s.AppendLine("limit = { lower = "+F((double)j[6])+", upper = "+F((double)j[7])+", effort = "+F((double)j[8])+", velocity = "+F((double)j[9])+" }"); s.AppendLine("dynamics = { armature = "+F((double)j[10])+", damping = "+F((double)j[11])+", friction = 0.0 }"); }
      s.AppendLine(); }
    foreach(var p in new[]{Tuple.Create("FL_hip","RL_hip"),Tuple.Create("RL_hip","RR_hip"),Tuple.Create("FR_hip","RL_hip"),Tuple.Create("FL_hip","RR_hip"),Tuple.Create("FL_hip","FR_hip"),Tuple.Create("FR_hip","RR_hip")}){ s.AppendLine("[[collision_pair]]"); s.AppendLine("link_a = \""+p.Item1+"\""); s.AppendLine("link_b = \""+p.Item2+"\""); s.AppendLine("enabled = false"); s.AppendLine(); }
    s.AppendLine("# Actuators are in joint space (gear = 1.0), same as the existing namiashi.misa.");
    s.AppendLine("# Knee: MG4005-i10 (on the thigh) -> 18T pinion -> 33T gear -> parallel link -> calf. Calf angle = -(18/33) x knee-motor angle");
    s.AppendLine("# relative to the thigh (direction reversal to be confirmed on hardware). The 33/18 reduction is folded into the calf joint:");
    s.AppendLine("# effort x 33/18, velocity / (33/18), armature x (33/18)^2 (same convention as articara tests/fixtures/namiashi/rescale_mass.py).");
    s.AppendLine("# The parallel link has no extra ratio (crank 20 mm both sides, rod 120.385 = 152.26 - 31.875), so knee motor angle and calf angle are linear.");
    foreach(var j in J){ if((string)j[1]=="fixed") continue; bool arm=((string)j[0]).StartsWith("arm"); s.AppendLine("[[actuator]]"); s.AppendLine("name = \""+j[0]+"_motor\""); s.AppendLine("mode = \"Position\""); s.AppendLine("kp = "+(arm?"5.0":"100.0")); s.AppendLine("kv = "+(arm?"0.5":"1.2")); s.AppendLine("joints = [{ name = \""+j[0]+"\", gear = 1.0 }]"); s.AppendLine(); }
    s.AppendLine("[[sensor]]"); s.AppendLine("name = \"trunk_imu\""); s.AppendLine("link = \"trunk\""); s.AppendLine("update_rate = 200.0"); s.AppendLine("kind = { imu = { gyro_noise = 0.0, accel_noise = 0.0 } }"); s.AppendLine();
    // poses: knee must stay inside [-2.705, -0.716]
    var stand=new Dictionary<string,double>(); foreach(var L in new[]{"FL","FR","RL","RR"}){ stand[L+"_hip_joint"]=0; stand[L+"_thigh_joint"]=0.8; stand[L+"_calf_joint"]=-1.6; } stand["arm_pitch_joint"]=0;
    var fold=new Dictionary<string,double>(); foreach(var L in new[]{"FL","FR","RL","RR"}){ fold[L+"_hip_joint"]=0; fold[L+"_thigh_joint"]=1.3; fold[L+"_calf_joint"]=-2.6; } fold["arm_pitch_joint"]=0;
    var ext=new Dictionary<string,double>(); foreach(var L in new[]{"FL","FR","RL","RR"}){ ext[L+"_hip_joint"]=0; ext[L+"_thigh_joint"]=0.4; ext[L+"_calf_joint"]=-0.8; } ext["arm_pitch_joint"]=0;
    foreach(var ps in new[]{Tuple.Create("stand",stand,0.5),Tuple.Create("fold",fold,0.5),Tuple.Create("extend",ext,0.4)}){ s.AppendLine("[[pose]]"); s.AppendLine("name = \""+ps.Item1+"\""); s.AppendLine("duration = "+F(ps.Item3)); s.AppendLine("kind = \"QuinticSmooth\""); s.AppendLine("[pose.angles]"); foreach(var kv in ps.Item2.OrderBy(k=>k.Key,StringComparer.Ordinal)) s.AppendLine(kv.Key+" = "+F(kv.Value)); s.AppendLine(); }
    s.AppendLine("[home]"); s.AppendLine("base_position = [0.0, 0.0, 0.0]"); s.AppendLine("base_orientation = [0.0, 0.0, 0.0, 1.0]"); s.AppendLine("[home.joint_positions]"); foreach(var kv in stand.OrderBy(k=>k.Key,StringComparer.Ordinal)) s.AppendLine(kv.Key+" = "+F(kv.Value));
    return s.ToString(); }
  static string InertialToml(Link l){ return "inertial = { mass = "+F(l.m)+", ixx = "+F(l.I[0,0])+", iyy = "+F(l.I[1,1])+", izz = "+F(l.I[2,2])+", ixy = "+F(l.I[0,1])+", ixz = "+F(l.I[0,2])+", iyz = "+F(l.I[1,2])+", origin = { xyz = "+F3(l.c)+" } }"; }

  static string Urdf(List<Link> links,List<object[]> J){
    var s=new StringBuilder(); string pk="package://namiashi_lw1_description/";
    s.AppendLine("<?xml version=\"1.0\" encoding=\"utf-8\"?>");
    s.AppendLine("<!-- namiashi with LW1 legs. Generated from namiashi_lw1.misa data (2026-11-22). Knee reduction 33/18 is folded into calf joint limits; see README.md -->");
    s.AppendLine("<robot name=\"namiashi_lw1_description\">");
    foreach(var l in links){ string nm=l.name; s.AppendLine("  <link name=\""+nm+"\">");
      s.AppendLine("    <inertial><origin xyz=\""+X(l.c)+"\" rpy=\"0 0 0\"/><mass value=\""+F(l.m)+"\"/><inertia ixx=\""+F(l.I[0,0])+"\" ixy=\""+F(l.I[0,1])+"\" ixz=\""+F(l.I[0,2])+"\" iyy=\""+F(l.I[1,1])+"\" iyz=\""+F(l.I[1,2])+"\" izz=\""+F(l.I[2,2])+"\"/></inertial>");
      if(nm=="trunk"){ s.AppendLine("    <visual><origin xyz=\"0 0 0\" rpy=\"0 0 0\"/><geometry><mesh filename=\""+pk+"meshes/trunk.stl\"/></geometry><material name=\"white_gray\"><color rgba=\"0.8235 0.8235 0.8235 1\"/></material></visual>");
        s.AppendLine("    <collision><origin xyz=\"0 0 0.0156436\" rpy=\"0 0 0\"/><geometry><box size=\"0.1987451 0.1259047 0.0928706\"/></geometry></collision>"); }
      else if(nm.EndsWith("_hip")){ s.AppendLine("    <visual><origin xyz=\"0 0 0\" rpy=\""+X(HipRpy(nm.Substring(0,2)))+"\"/><geometry><mesh filename=\""+pk+"meshes/hip.stl\"/></geometry><material name=\"gold\"><color rgba=\"0.8118 0.6784 0.302 1\"/></material></visual>");
        s.AppendLine("    <collision><origin xyz=\"0 0 0\" rpy=\"1.57075 0 0\"/><geometry><cylinder radius=\"0.034\" length=\"0.04\"/></geometry></collision>"); }
      else if(nm.EndsWith("_thigh")){ s.AppendLine("    <visual><origin xyz=\"0 0 0\" rpy=\"0 0 0\"/><geometry><mesh filename=\""+pk+VisMesh(nm)+"\"/></geometry><material name=\"white_blue\"><color rgba=\"0.4627 0.8 0.9922 1\"/></material></visual>");
        s.AppendLine("    <collision><origin xyz=\"0 0 -0.076\" rpy=\"0 0 0\"/><geometry><box size=\"0.06 0.035 0.2\"/></geometry></collision>"); }
      else if(nm.EndsWith("_calf")){ s.AppendLine("    <visual><origin xyz=\"0 0 0\" rpy=\"0 0 0\"/><geometry><mesh filename=\""+pk+VisMesh(nm)+"\"/></geometry><material name=\"white_blue\"><color rgba=\"0.4627 0.8 0.9922 1\"/></material></visual>");
        s.AppendLine("    <collision><origin xyz=\"0 0 -0.076\" rpy=\"0 0 0\"/><geometry><box size=\"0.02 0.016 0.144\"/></geometry></collision>"); }
      else if(nm.EndsWith("_foot")){ s.AppendLine("    <visual><geometry><sphere radius=\"0.016\"/></geometry><material name=\"white_black\"><color rgba=\"0.494 0.494 0.494 1\"/></material></visual>");
        s.AppendLine("    <collision><geometry><sphere radius=\"0.016\"/></geometry></collision>"); }
      s.AppendLine("  </link>"); }
    s.AppendLine("  <link name=\"arm\">"); s.AppendLine("    <inertial><origin xyz=\"0.08315 -0.02336 0.00765\" rpy=\"0 0 0\"/><mass value=\"0.04805\"/><inertia ixx=\"0.00002\" ixy=\"-0.00001\" ixz=\"0.00001\" iyy=\"0.00034\" iyz=\"0\" izz=\"0.00034\"/></inertial>");
    s.AppendLine("    <visual><origin xyz=\"0 0.025 0\" rpy=\"0 0 0\"/><geometry><mesh filename=\""+pk+"meshes/arm.stl\"/></geometry><material name=\"white_black\"><color rgba=\"0.494 0.494 0.494 1\"/></material></visual>");
    s.AppendLine("    <collision><origin xyz=\"0.08 -0.0014 0.038\" rpy=\"0 0 0\"/><geometry><box size=\"0.062 0.016 0.024\"/></geometry></collision>");
    s.AppendLine("    <collision><origin xyz=\"0.125 -0.0014 0.019\" rpy=\"0 0.752 0\"/><geometry><box size=\"0.0585 0.016 0.024\"/></geometry></collision>");
    s.AppendLine("    <collision><origin xyz=\"0.2 -0.0014 0.002\" rpy=\"0 0 0\"/><geometry><box size=\"0.1 0.016 0.02\"/></geometry></collision>");
    s.AppendLine("    <collision><origin xyz=\"0.265 -0.0014 0.016\" rpy=\"1.57075 0 0\"/><geometry><cylinder radius=\"0.024\" length=\"0.016\"/></geometry></collision>");
    s.AppendLine("  </link>");
    foreach(var j in J){ s.AppendLine("  <joint name=\""+j[0]+"\" type=\""+j[1]+"\">"); s.AppendLine("    <origin xyz=\""+X((double[])j[4])+"\" rpy=\"0 0 0\"/>"); s.AppendLine("    <parent link=\""+j[2]+"\"/>"); s.AppendLine("    <child link=\""+j[3]+"\"/>");
      if((string)j[1]!="fixed"){ s.AppendLine("    <axis xyz=\""+X((double[])j[5])+"\"/>"); s.AppendLine("    <limit lower=\""+F((double)j[6])+"\" upper=\""+F((double)j[7])+"\" effort=\""+F((double)j[8])+"\" velocity=\""+F((double)j[9])+"\"/>"); s.AppendLine("    <dynamics damping=\""+F((double)j[11])+"\" friction=\"0\"/>"); }
      s.AppendLine("  </joint>"); }
    foreach(var j in J){ if((string)j[1]=="fixed") continue; string n=(string)j[0]; bool knee=n.EndsWith("_calf_joint");
      s.AppendLine("  <transmission name=\""+n+"_tran\"><type>transmission_interface/SimpleTransmission</type><joint name=\""+n+"\"><hardwareInterface>hardware_interface/EffortJointInterface</hardwareInterface></joint><actuator name=\""+n+"_motor\"><hardwareInterface>hardware_interface/EffortJointInterface</hardwareInterface><mechanicalReduction>"+(knee?"1":"1")+"</mechanicalReduction></actuator></transmission>"+(knee?"  <!-- joint-space actuator; physical knee motor -> calf is 33/18 (folded into limit/armature) -->":"")); }
    s.AppendLine("</robot>"); return s.ToString(); }
  static string X(double[] v){ return F(v[0])+" "+F(v[1])+" "+F(v[2]); }

  static string Mjcf(List<Link> links,List<object[]> J,Link trunk){
    var byName=links.ToDictionary(l=>l.name); var s=new StringBuilder();
    s.AppendLine("<!-- namiashi with LW1 legs. Generated 2026-11-22 from the same data as namiashi_lw1.misa / URDF. -->");
    s.AppendLine("<mujoco model=\"namiashi_lw1\">");
    s.AppendLine("  <compiler angle=\"radian\" meshdir=\"../meshes\" autolimits=\"true\"/>");
    s.AppendLine("  <option timestep=\"0.001\" integrator=\"implicitfast\"/>");
    s.AppendLine("  <default><geom contype=\"0\" conaffinity=\"0\" group=\"2\"/><default class=\"col\"><geom contype=\"1\" conaffinity=\"1\" group=\"3\" friction=\"0.8 0.02 0.01\" rgba=\"0.8 0.3 0.3 0.3\"/></default></default>");
    s.AppendLine("  <asset>"); foreach(var m in new[]{"trunk","hip","arm","thigh_lw1k_R","thigh_lw1k_L","calf_c12_1_R","calf_c12_1_L"}) s.AppendLine("    <mesh name=\""+m+"\" file=\""+m+".stl\"/>");
    s.AppendLine("    <texture name=\"grid\" type=\"2d\" builtin=\"checker\" rgb1=\"0.2 0.3 0.4\" rgb2=\"0.3 0.4 0.5\" width=\"512\" height=\"512\"/><material name=\"grid\" texture=\"grid\" texrepeat=\"8 8\"/>"); s.AppendLine("  </asset>");
    s.AppendLine("  <worldbody>"); s.AppendLine("    <light pos=\"0 0 3\" dir=\"0 0 -1\"/>"); s.AppendLine("    <geom name=\"floor\" type=\"plane\" size=\"5 5 0.1\" material=\"grid\" contype=\"1\" conaffinity=\"1\" group=\"0\"/>");
    s.AppendLine("    <body name=\"trunk\" pos=\"0 0 0.30\">"); s.AppendLine("      <freejoint name=\"root\"/>");
    s.AppendLine("      "+Inert(trunk)); s.AppendLine("      <site name=\"imu\" pos=\"0 0 0\"/>");
    s.AppendLine("      <geom type=\"mesh\" mesh=\"trunk\" rgba=\"0.82 0.82 0.82 1\"/>"); s.AppendLine("      <geom class=\"col\" type=\"box\" pos=\"0 0 0.0156436\" size=\"0.0993726 0.0629524 0.0464353\"/>");
    s.AppendLine("      <body name=\"arm\" pos=\"0.097 0 0.066\">"); s.AppendLine("        <inertial pos=\"0.08315 -0.02336 0.00765\" mass=\"0.04805\" fullinertia=\"0.00002 0.00034 0.00034 -0.00001 0.00001 0\"/>");
    s.AppendLine("        <joint name=\"arm_pitch_joint\" axis=\"0 1 0\" range=\"-2.3 0.85\" armature=\"0.0014\" damping=\"0.1\"/>"); s.AppendLine("        <geom type=\"mesh\" mesh=\"arm\" pos=\"0 0.025 0\" rgba=\"0.49 0.49 0.49 1\"/>");
    s.AppendLine("        <geom class=\"col\" type=\"box\" pos=\"0.08 -0.0014 0.038\" size=\"0.031 0.008 0.012\"/><geom class=\"col\" type=\"box\" pos=\"0.125 -0.0014 0.019\" euler=\"0 0.752 0\" size=\"0.02925 0.008 0.012\"/><geom class=\"col\" type=\"box\" pos=\"0.2 -0.0014 0.002\" size=\"0.05 0.008 0.01\"/><geom class=\"col\" type=\"cylinder\" pos=\"0.265 -0.0014 0.016\" euler=\"1.57075 0 0\" size=\"0.024 0.008\"/>");
    s.AppendLine("      </body>");
    foreach(var L in new[]{"FL","FR","RL","RR"}){
      Func<string,object[]> jn=n=>J.First(x=>(string)x[0]==n);
      var jh=jn(L+"_hip_joint"); var jt=jn(L+"_thigh_joint"); var jc=jn(L+"_calf_joint"); var jf=jn(L+"_foot_fixed");
      string ind="      ";
      s.AppendLine(ind+"<body name=\""+L+"_hip\" pos=\""+X((double[])jh[4])+"\">"); s.AppendLine(ind+"  "+Inert(byName[L+"_hip"])); s.AppendLine(ind+"  "+Jx(jh));
      var hr=HipRpy(L); s.AppendLine(ind+"  <geom type=\"mesh\" mesh=\"hip\" euler=\""+X(hr)+"\" rgba=\"0.81 0.68 0.3 1\"/>"); s.AppendLine(ind+"  <geom class=\"col\" type=\"cylinder\" euler=\"1.57075 0 0\" size=\"0.034 0.02\"/>");
      s.AppendLine(ind+"  <body name=\""+L+"_thigh\" pos=\""+X((double[])jt[4])+"\">"); s.AppendLine(ind+"    "+Inert(byName[L+"_thigh"])); s.AppendLine(ind+"    "+Jx(jt));
      s.AppendLine(ind+"    <geom type=\"mesh\" mesh=\""+Path.GetFileNameWithoutExtension(VisMesh(L+"_thigh"))+"\" rgba=\"0.46 0.8 0.99 1\"/>"); s.AppendLine(ind+"    <geom class=\"col\" type=\"box\" pos=\"0 0 -0.076\" size=\"0.03 0.0175 0.1\"/>");
      s.AppendLine(ind+"    <body name=\""+L+"_calf\" pos=\""+X((double[])jc[4])+"\">"); s.AppendLine(ind+"      "+Inert(byName[L+"_calf"])); s.AppendLine(ind+"      "+Jx(jc));
      s.AppendLine(ind+"      <geom type=\"mesh\" mesh=\""+Path.GetFileNameWithoutExtension(VisMesh(L+"_calf"))+"\" rgba=\"0.46 0.8 0.99 1\"/>"); s.AppendLine(ind+"      <geom class=\"col\" type=\"box\" pos=\"0 0 -0.076\" size=\"0.01 0.008 0.072\"/>");
      s.AppendLine(ind+"      <body name=\""+L+"_foot\" pos=\""+X((double[])jf[4])+"\">"); s.AppendLine(ind+"        "+Inert(byName[L+"_foot"]));
      s.AppendLine(ind+"        <geom name=\""+L+"_foot\" class=\"col\" type=\"sphere\" size=\"0.016\" condim=\"3\" friction=\"0.8 0.02 0.01\"/>"); s.AppendLine(ind+"        <site name=\""+L+"_foot\" size=\"0.005\"/>");
      s.AppendLine(ind+"      </body>"); s.AppendLine(ind+"    </body>"); s.AppendLine(ind+"  </body>"); s.AppendLine(ind+"</body>"); }
    s.AppendLine("    </body>"); s.AppendLine("  </worldbody>");
    s.AppendLine("  <contact>"); foreach(var p in new[]{Tuple.Create("FL_hip","RL_hip"),Tuple.Create("RL_hip","RR_hip"),Tuple.Create("FR_hip","RL_hip"),Tuple.Create("FL_hip","RR_hip"),Tuple.Create("FL_hip","FR_hip"),Tuple.Create("FR_hip","RR_hip")}) s.AppendLine("    <exclude body1=\""+p.Item1+"\" body2=\""+p.Item2+"\"/>");
    foreach(var L in new[]{"FL","FR","RL","RR"}){ s.AppendLine("    <exclude body1=\"trunk\" body2=\""+L+"_hip\"/>"); s.AppendLine("    <exclude body1=\""+L+"_hip\" body2=\""+L+"_thigh\"/>"); s.AppendLine("    <exclude body1=\""+L+"_thigh\" body2=\""+L+"_calf\"/>"); }
    s.AppendLine("  </contact>");
    s.AppendLine("  <!-- joint-space torque actuators; knee ctrlrange already includes the 33/18 reduction -->"); s.AppendLine("  <actuator>");
    foreach(var j in J){ if((string)j[1]=="fixed") continue; s.AppendLine("    <motor name=\""+j[0]+"_motor\" joint=\""+j[0]+"\" ctrlrange=\""+F(-(double)j[8])+" "+F((double)j[8])+"\"/>"); }
    s.AppendLine("  </actuator>");
    s.AppendLine("  <sensor><gyro name=\"imu_gyro\" site=\"imu\"/><accelerometer name=\"imu_acc\" site=\"imu\"/><framequat name=\"imu_quat\" objtype=\"site\" objname=\"imu\"/></sensor>");
    s.AppendLine("</mujoco>"); return s.ToString(); }
  static string Inert(Link l){ return "<inertial pos=\""+X(l.c)+"\" mass=\""+F(l.m)+"\" fullinertia=\""+F(l.I[0,0])+" "+F(l.I[1,1])+" "+F(l.I[2,2])+" "+F(l.I[0,1])+" "+F(l.I[0,2])+" "+F(l.I[1,2])+"\"/>"; }
  static string Jx(object[] j){ return "<joint name=\""+j[0]+"\" axis=\""+X((double[])j[5])+"\" range=\""+F((double)j[6])+" "+F((double)j[7])+"\" armature=\""+F((double)j[10])+"\" damping=\""+F((double)j[11])+"\" actuatorfrcrange=\""+F(-(double)j[8])+" "+F((double)j[8])+"\"/>"; }

  // ---------------- STL transform ----------------
  static List<float[]> ReadStl(string p){ var b=File.ReadAllBytes(p); uint n=BitConverter.ToUInt32(b,80); var r=new List<float[]>(); for(int i=0;i<n;i++){ int o=84+i*50+12; var t=new float[9]; for(int k=0;k<9;k++) t[k]=BitConverter.ToSingle(b,o+k*4); r.Add(t);} return r; }
  static void WriteStl(string p,List<float[]> tris){ using(var w=new BinaryWriter(File.Create(p))){ w.Write(new byte[80]); w.Write((uint)tris.Count); foreach(var t in tris){ float ux=t[3]-t[0],uy=t[4]-t[1],uz=t[5]-t[2],vx=t[6]-t[0],vy=t[7]-t[1],vz=t[8]-t[2]; float nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx; float nl=(float)Math.Sqrt(nx*nx+ny*ny+nz*nz); if(nl>0){nx/=nl;ny/=nl;nz/=nl;} w.Write(nx);w.Write(ny);w.Write(nz); foreach(var v in t) w.Write(v); w.Write((ushort)0);} } }
  static void StlX(string a1,string a2,string outR,string outL,bool thigh){ var src=ReadStl(a1); if(a2!=null) src.AddRange(ReadStl(a2)); var R=new List<float[]>(); var Lm=new List<float[]>();
    foreach(var t in src){ var o=new float[9]; for(int v=0;v<3;v++){ double x=t[v*3],y=t[v*3+1],z=t[v*3+2]; double[] q= thigh? Th(x,y,z) : Cf(x,y,z); o[v*3]=(float)q[0];o[v*3+1]=(float)q[1];o[v*3+2]=(float)q[2]; } R.Add(o);
      var m=new float[9]; for(int v=0;v<3;v++){ int s=(v==0?0:(v==1?2:1)); m[v*3]=o[s*3]; m[v*3+1]=-o[s*3+1]; m[v*3+2]=o[s*3+2]; } Lm.Add(m); }
    WriteStl(outR,R); WriteStl(outL,Lm); }
}
