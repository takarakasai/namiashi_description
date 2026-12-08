using System;
using System.Runtime.InteropServices;
using SolidWorks.Interop.sldworks;

// mp asm <doc-endswith>           : leaf components mass props in assembly (world) frame
// mp open <path.SLDASM|SLDPRT>    : open read-only silent
// mp step <path.step>             : import step, print per-body volume/com/inertia (density 1 g/cm3), close
// mp part <path.SLDPRT>           : open part read-only, print mass props, keep open
class P {
  static ISldWorks sw;
  static void Main(string[] a) {
    Console.OutputEncoding = System.Text.Encoding.UTF8;
    sw = (ISldWorks)Marshal.GetActiveObject("SldWorks.Application");
    var inv = System.Globalization.CultureInfo.InvariantCulture;
    string cmd = a[0];
    if (cmd == "open") {
      int e=0,w=0; int t = a[1].ToUpper().EndsWith(".SLDASM")?2:1;
      var m=sw.OpenDoc6(a[1],t,1|2,"",ref e,ref w); // readonly|silent
      Console.WriteLine("err "+e+" warn "+w+" ok "+(m!=null));
    } else if (cmd == "asm") {
      var m = FindDoc(a[1]); var asm=(IAssemblyDoc)m;
      object[] comps=(object[])asm.GetComponents(false);
      foreach(object o in comps){ var c=(IComponent2)o;
        if(c.GetSuppression()==0) continue;
        object[] ch=(object[])c.GetChildren(); if(ch!=null && ch.Length>0) continue;
        var md=(IModelDoc2)c.GetModelDoc2(); if(md==null){ Console.WriteLine("NODOC|"+c.Name2); continue; }
        try {
          var mp=(IMassProperty)md.Extension.CreateMassProperty();
          if(mp==null){ Console.WriteLine("NOMP|"+c.Name2); continue; }
          double mass=mp.Mass; double[] com=(double[])mp.CenterOfMass; double[] I=(double[])mp.GetMomentOfInertia(0);
          double[] T=(double[])((MathTransform)c.Transform2).ArrayData;
          // world com
          double[] cw=X(T,com);
          // rotate inertia: Iw = R^T I R where part->world uses rows T[0..2] as images of x axis
          double[,] R=new double[3,3]; for(int i=0;i<3;i++) for(int j=0;j<3;j++) R[i,j]=T[i*3+j]; // p_w = sum_i p_i * R[i,:]
          double[,] Ip=new double[3,3]; for(int i=0;i<3;i++) for(int j=0;j<3;j++) Ip[i,j]=(i==j?1:-1)*I[i*3+j]; /* SW gives +integral products; convert to tensor */
          double[,] Iw=new double[3,3];
          for(int i=0;i<3;i++) for(int j=0;j<3;j++){ double s=0; for(int k=0;k<3;k++) for(int l=0;l<3;l++) s+=R[k,i]*Ip[k,l]*R[l,j]; Iw[i,j]=s; }
          string mat=""; var pd=md as IPartDoc; if(pd!=null){ string db; mat=pd.GetMaterialPropertyName2("",out db); }
          bool ov=false; try{ ov=mp.OverrideMass; }catch{}
          Console.WriteLine(string.Format(inv,"C|{0}|{1}|{2:F6}|{3:F3},{4:F3},{5:F3}|{6:E4},{7:E4},{8:E4},{9:E4},{10:E4},{11:E4}|{12}|{13}|hid={14}",
            c.Name2, System.IO.Path.GetFileName(c.GetPathName()), mass, cw[0]*1000,cw[1]*1000,cw[2]*1000, Iw[0,0],Iw[1,1],Iw[2,2],Iw[0,1],Iw[0,2],Iw[1,2], mat, ov, c.IsHidden(true)));
        } catch(Exception ex){ Console.WriteLine("ERR|"+c.Name2+"|"+ex.Message); }
      }
    } else if (cmd == "part" || cmd == "step") {
      IModelDoc2 md;
      if(cmd=="step"){ int err=0; var imp=(IImportStepData)sw.GetImportFileData(a[1]); md=(IModelDoc2)sw.LoadFile4(a[1],"r",imp,ref err); Console.WriteLine("load err "+err); }
      else { int e=0,w=0; md=sw.OpenDoc6(a[1],1,1|2,"",ref e,ref w); }
      if(md==null){ Console.WriteLine("null doc"); return; }
      var pd=md as IPartDoc;
      if(pd!=null){ object[] bodies=(object[])pd.GetBodies2(0,true);
        if(bodies!=null) foreach(object bo in bodies){ var b=(IBody2)bo; double[] p=(double[])b.GetMassProperties(1000.0);
          Console.WriteLine(string.Format(inv,"B|{0}|vol_cm3={1:F4}|com_mm={2:F3},{3:F3},{4:F3}|I_kgm2(rho=1000)={5:E5},{6:E5},{7:E5},{8:E5},{9:E5},{10:E5}|mass_g(rho1)={11:F4}",
            b.Name,p[3]*1e6,p[0]*1000,p[1]*1000,p[2]*1000,p[6],p[7],p[8],p[9],p[10],p[11],p[5]*1000)); }
        double[] bb=(double[])pd.GetPartBox(true); if(bb!=null) Console.WriteLine(string.Format(inv,"BOX {0:F2},{1:F2},{2:F2} .. {3:F2},{4:F2},{5:F2}",bb[0]*1000,bb[1]*1000,bb[2]*1000,bb[3]*1000,bb[4]*1000,bb[5]*1000));
      }
      var mp=(IMassProperty)md.Extension.CreateMassProperty();
      if(mp!=null){ double[] com=(double[])mp.CenterOfMass; double[] I=(double[])mp.GetMomentOfInertia(0);
        string mat=""; if(pd!=null){ string db; mat=pd.GetMaterialPropertyName2("",out db);}
        Console.WriteLine(string.Format(inv,"M|mass_g={0:F4}|com_mm={1:F3},{2:F3},{3:F3}|I={4:E5},{5:E5},{6:E5},{7:E5},{8:E5},{9:E5}|mat={10}",mp.Mass*1000,com[0]*1000,com[1]*1000,com[2]*1000,I[0],I[4],I[8],I[1],I[2],I[5],mat)); }
      if(cmd=="step") sw.CloseDoc(md.GetTitle());
    } else if (cmd == "tess") {
      int err=0; var imp=(IImportStepData)sw.GetImportFileData(a[1]); var md=(IModelDoc2)sw.LoadFile4(a[1],"r",imp,ref err);
      Console.WriteLine("load err "+err+" doc "+(md!=null));
      var pd=(IPartDoc)md; object[] bodies=null;
      try { bodies=(object[])pd.GetBodies2(-1,false); } catch(Exception ex){ Console.WriteLine("GB "+ex.GetType().Name); }
      if(bodies==null){ bodies=(object[])pd.GetBodies2(1,false); Console.WriteLine("sheet bodies "+(bodies==null?0:bodies.Length)); }
      double V=0; double[] S1=new double[3]; double[,] S2=new double[3,3]; int nt=0, nb=0, badf=0;
      var stl = a.Length>2 ? new System.IO.BinaryWriter(System.IO.File.Create(a[2])) : null; var tris=new System.Collections.Generic.List<float>();
      foreach(object bo in bodies){ var b=(IBody2)bo; nb++; object[] faces=null; try{ faces=(object[])b.GetFaces(); }catch(Exception ex){ Console.WriteLine("GF "+ex.GetType().Name+" "+((System.Runtime.InteropServices.ExternalException)ex).ErrorCode); continue;} if(faces==null) continue;
        foreach(object fo in faces){ var f=(IFace2)fo; float[] tr=null; object to=f.GetTessTriangles(true); if(to is float[]) tr=(float[])to; else if(to is double[]){ var dd=(double[])to; tr=new float[dd.Length]; for(int z=0;z<dd.Length;z++) tr[z]=(float)dd[z]; } else { badf++; if(badf<3) Console.WriteLine("TT type "+(to==null?"null":to.GetType().FullName)); continue; } if(tr==null) continue;
          for(int i=0;i+8<tr.Length;i+=9){ double[] p=new double[]{tr[i],tr[i+1],tr[i+2]}, q=new double[]{tr[i+3],tr[i+4],tr[i+5]}, r=new double[]{tr[i+6],tr[i+7],tr[i+8]};
            for(int k=0;k<9;k++) tris.Add(tr[i+k]);
            double v=(p[0]*(q[1]*r[2]-q[2]*r[1]) - p[1]*(q[0]*r[2]-q[2]*r[0]) + p[2]*(q[0]*r[1]-q[1]*r[0]))/6.0; V+=v; nt++;
            for(int j=0;j<3;j++) S1[j]+=v*(p[j]+q[j]+r[j])/4.0;
            for(int j=0;j<3;j++) for(int k=0;k<3;k++) S2[j,k]+= v/20.0*( p[j]*p[k]+q[j]*q[k]+r[j]*r[k] + (p[j]+q[j]+r[j])*(p[k]+q[k]+r[k]) );
          } } }
      if(stl!=null){ stl.Write(new byte[80]); stl.Write((uint)(tris.Count/9)); for(int i=0;i<tris.Count;i+=9){ for(int k=0;k<3;k++) stl.Write(0f); for(int k=0;k<9;k++) stl.Write(tris[i+k]*1000f); stl.Write((ushort)0);} stl.Close(); }
      double[] c={S1[0]/V,S1[1]/V,S1[2]/V};
      // inertia about com, density 1000 kg/m3
      double rho=1000; double[,] C=new double[3,3]; for(int j=0;j<3;j++) for(int k=0;k<3;k++) C[j,k]=rho*(S2[j,k]-V*c[j]*c[k]);
      double Ixx=C[1,1]+C[2,2], Iyy=C[0,0]+C[2,2], Izz=C[0,0]+C[1,1], Ixy=-C[0,1], Ixz=-C[0,2], Iyz=-C[1,2];
      Console.WriteLine(string.Format(inv,"T|bodies={0}|tris={1}|vol_cm3={2:F4}|com_mm={3:F3},{4:F3},{5:F3}|I(rho1000)={6:E5},{7:E5},{8:E5},{9:E5},{10:E5},{11:E5}",nb,nt,V*1e6,c[0]*1000,c[1]*1000,c[2]*1000,Ixx,Iyy,Izz,Ixy,Ixz,Iyz));
      sw.CloseDoc(md.GetTitle());
    } else if (cmd == "close") {
      var m=FindDoc(a[1]); if(m!=null){ sw.CloseDoc(m.GetTitle()); Console.WriteLine("closed"); }
    } else if (cmd == "docs") {
      object[] docs=(object[])sw.GetDocuments(); if(docs!=null) foreach(object o in docs){ var m=(IModelDoc2)o; Console.WriteLine(m.GetPathName()+" | "+m.GetTitle()+" | ro "+m.IsOpenedReadOnly()+" | dirty "+m.GetSaveFlag()); }
    }
  }
  static double[] X(double[] T,double[] p){ double s=T[12];
    return new double[]{ (p[0]*T[0]+p[1]*T[3]+p[2]*T[6])*s+T[9], (p[0]*T[1]+p[1]*T[4]+p[2]*T[7])*s+T[10], (p[0]*T[2]+p[1]*T[5]+p[2]*T[8])*s+T[11] }; }
  static IModelDoc2 FindDoc(string name){ object[] ds=(object[])sw.GetDocuments(); if(ds==null) return null; foreach(object o in ds){var m=(IModelDoc2)o; if(m.GetPathName().EndsWith(name,StringComparison.OrdinalIgnoreCase)||m.GetTitle().StartsWith(name,StringComparison.OrdinalIgnoreCase)) return m;} return null; }
}
