"""Numerical redraw of revised Fig. 4. See the archived Fig4.pdf for the structure drawings."""
import matplotlib.pyplot as plt
import numpy as np

from main_figures.plot_benchmark import (read, save, panels, table, key, STYLE,
                                         H, T, DARK, GREY, GOLD, INK)


def render(root, out):
    with plt.rc_context(STYLE):
        fig, (a,b,c,d,e,f,g,h) = panels(
            ["New qualifying cyclic molecules in H", "New qualifying cyclic molecules in T",
             "Earlier families gaining members", "First appearance of retained scaffolds",
             "C4132 in task H", "C0250 in task H",
             "Molecules on 56 shared scaffolds", "Predicted density on shared scaffolds"], 12.9)
        raw = read(root,"analysis/long_blocks.csv")
        data = {t:[r for r in raw if r["task"] == t] for t in "HT"}
        blocks = [r["first"]+"–"+r["last"] for r in data["H"]]
        for ax,task,col in [(a,"H",H),(b,"T",T)]:
            rows = data[task]
            bottom = np.zeros(4)
            for field, colour, name in [("first_qualifying",col,"First"),
                                        ("extra_earlier_blocks",GOLD,"Earlier family"),
                                        ("extra_same_block",GREY,"Same interval")]:
                y = np.array([int(r[field]) for r in rows])
                ax.bar(blocks, y, bottom=bottom, color=colour, width=.72, label=name)
                bottom += y
            for j,count in enumerate(bottom):
                ax.annotate(f"{count:.0f}",(j,count),ha="center",xytext=(0,4),textcoords="offset points")
            ax.set(ylim=(0, max(bottom)*1.37), xlabel="Rounds")
            key(ax,3)
        for k,(t,col) in enumerate([("H",H),("T",T)]):
            y = [int(r["earlier_families_growing"]) for r in data[t][1:]]
            c.bar_label(c.bar(np.arange(3)+.35*(k-.5), y, .35, label="Task "+t, color=col),padding=2)
        c.set(xticks=range(3),xticklabels=blocks[1:],ylim=(0,157),xlabel="Rounds")
        key(c,2)
        vals = [[label] for label in blocks]
        for z in ("first_valid","first_qualifying"):
            for t in "HT":
                for j,row in enumerate(data[t]):
                    vals[j].append(f"{int(row[z]):,}")
        table(d,["Rounds","Valid H","Valid T","Qual. H","Qual. T"], vals,[.22,.19,.19,.2,.2])
        sources = {r["code"]:r for r in read(root,"supplement/five_sources.csv")}
        for ax,code in [(e,"C4132"),(f,"C0250")]:
            r = sources[code]
            values = [["Density (g cm⁻³)", r["density_model_g_cm3"],r["density_crystal_g_cm3"]],
                      ["Velocity (m s⁻¹)", r["velocity_model_m_s"],r["velocity_calculated_literature_m_s"]]]
            table(ax, ["Property","Prediction","Literature"], values,[.42,.28,.30], height=.57)
            ax.text(.5,.87,"First seen in round "+r["first_round"],ha="center",transform=ax.transAxes)
            ax.text(.5,.03,"Crystal density at "+r["crystal_temperature_K"]+" K. Literature velocity is calculated.",
                    ha="center",fontsize=8.2,transform=ax.transAxes)
        pairs = read(root,"long_runs/shared_counts.csv")
        for t,sign,col in [("H",1,H),("T",-1,T)]:
            v = [sign*int(r[t+"_records"]) for r in pairs]
            g.bar(range(1,57), v, color=col, label=f"{t} (n = {abs(sum(v))})")
        g.axhline(0,color=DARK,lw=.65)
        g.set(xlim=(-.6,57),xticks=[1,10,20,30,40,50,56],xlabel="Scaffold rank by combined count",
              ylabel="Qualifying molecules", ylim=(-17,29))
        g.yaxis.set_major_formatter(lambda x,pos:f"{abs(x):g}")
        key(g,2)
        diff = [float(r["H_minus_T_g_cm3"]) for r in read(root,"long_runs/representative_pairs.csv")]
        for x in sorted(set(diff)):
            n = diff.count(x)
            h.scatter([x]*n,range(1,n+1),s=20,c=GOLD)
        h.set(xlabel="Predicted density difference, H − T (g cm⁻³)",ylabel="Scaffold pairs",
              ylim=(0,max(diff.count(x) for x in diff)+1.5),xlim=(-.015,max(diff)+.02))
        h.text(.98,.93,f"Median {np.median(diff):+.2f} g cm⁻³",ha="right",va="top",color=INK,transform=h.transAxes)
        save(fig,out,4)
