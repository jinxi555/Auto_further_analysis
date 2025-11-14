from .base_class import BaseClass
from single_cell_auto.util import *

class New_celltype_R(BaseClass):
    analysis_module = 'new_celltype_R'

    def get_script(self):
        seurat = self.input
        output = self.output
        updata = self.updata
        updata_bynewcelltype = self.updata_bynewcelltype  
        newseurat_col = self.newseurat_col
        filter_markers = self.filter_markers
        species = self.species 
        custom_ref = self.custom_ref
        xiangmuhao = self.project_info['项目单号'].split('-')[0]
        if updata:
            bl = 'TRUE'
        else:
            bl = 'FALSE'
        reduct = self.reduct
        newcelltype_file = self.Modified_file
        file_list = [f.strip() for f in newcelltype_file.split(',')]
        manual_file = None
        barcode_file = None

        if len(file_list) == 1:
            ext = file_list[0].lower().rsplit('.', 1)[-1] if '.' in file_list[0] else ''
            if ext == 'tsv':
                manual_file = file_list[0]
            elif ext == 'xls':
                barcode_file = file_list[0]
            else:
                jinggao(f"{file_list[0]} 文件后缀不对，只能是 .tsv 或 .xls！")
        elif len(file_list) == 2:
            exts = [f.lower().rsplit('.', 1)[-1] if '.' in f else '' for f in file_list]
            if 'tsv' in exts and 'xls' in exts:
                for f in file_list:
                    if f.lower().endswith('.tsv'):
                        manual_file = f
                    elif f.lower().endswith('.xls'):
                        barcode_file = f
            else:
                jinggao(f"{newcelltype_file} 后缀不对，两个文件必须一个 .tsv 一个 .xls！")
        else:
            jinggao(f"{newcelltype_file} 文件数量不对，只能是 1 或 2 个文件！")
        species_info = get_species_info(species=species)
        if custom_ref != "None":
            ref_dir = custom_ref
            anno = ref_dir + '/annotation/gene_annotation.xls'
        else:
            try:
                anno = species_info['anno']
            except KeyError:
                anno = '# 请手动填写！！！'
                jinggao(f'{species} 的 anno 在数据库中不存在 请手动填写！')
            except TypeError:
                anno = '# 请手动填写！！！'
                jinggao(f'{species} 在数据库中不存在 请手动填写！')
            else:
                ref_dir = anno
                anno = anno + 'annotation/gene_annotation.xls'
        out_script = f'{self.outdir}/cmd_new_celltype_R.sh'
        #### 物种信息保存至数据库
        database_add(config_path=out_script,config_info={'species':species})



        with open(out_script,"w") as f:
            f.write(f"""set -e
module purge && module load OESingleCell/3.0.d
Rscript /public/scRNA_works/pipeline/new-sctool/sctool  \\
    --input {seurat} \\
    --prefix h5seurat \\
    --output {output} \\
    --reduct {reduct} \\
    --update {bl} \\
    --assay RNA \\
    --dataslot counts,data,scale.data  \\
    --anno {ref_dir} \\
  sc_changecelltype \\
    --output_changecelltype changecelltype \\\n""")
            if manual_file:
                f.write(f"    --manualfile {manual_file} \\\n")
            if barcode_file:
                f.write(f"    --barcodefile {barcode_file} \\\n")
            f.write(f"""    --palette tableau20 \\
    --expr_table TRUE \\
  sc_summarize \\
    --output_summ ./ \\
    --groupby {newseurat_col} \\
    --facetby sampleid,group \\""")
            
            if updata_bynewcelltype:
                f.write(f"""
  sc_findallmarkers  \\
    --output_marker Markers \\
    --method presto \\
    --group_by {newseurat_col} \\
    --topn_marker 5 \\
    --avg_log2FC 1 \\
  sc_av_heatmap \\
    -g {output}/Markers/top5_markers_for_each_cluster_anno.xls \\
    -c {newseurat_col} \\
    --output_heatmap Markers/topmarker_gene_avg_heatmap \\
    --ccolors orangepurple \\
    --complexheatmap TRUE \\
    --topn 5 \\
  sc_visualize \\
    --output_visualize Markers \\
    --markers {output}/Markers/top5_markers_for_each_cluster_anno.xls \\
    --groupby new_celltype \\
    --topn 5 \\
    --topby gene_diff \\
    --vismethod vlnplot,featureplot,heatmap \\
    --order_fa TRUE \\
    --pointsize 0.3 \\
""")


            if updata_bynewcelltype: 
                if filter_markers:
                    f.write(f"""
Rscript /public/scRNA_works/pipeline/scRNA-seq_further_analysis/filter_markers.R \\
        -i {output}/Markers/all_markers_for_each_cluster_anno.xls \\
        -o {output}/ -n 100 -c gene_diff -s F \n
/public/scRNA_works/pipeline/scRNA-seq_further_analysis/enrichwrap.sh \\
        -i {output}/top100_markers_for_each_cluster.xls \\
        -g {ref_dir} \\
        -o {output}/top_markers_enrichment \\
        -m TRUE \\
        -n 7
""")
                else:
                    f.write(f"""
/public/scRNA_works/pipeline/scRNA-seq_further_analysis/enrichwrap.sh \\
            -i {output}/Markers/all_markers_for_each_cluster_anno.xls \\
            -g {ref_dir} \\
            -o {output}/top_markers_enrichment \\
            -m TRUE \\
            -n 7 \\
""")

                f.write("""
module purge
if command -v conda >/dev/null 2>&1; then
  [ "${CONDA_SHLVL:-0}" -gt 0 ] && { [ "$(type -t conda 2>/dev/null)" = "function" ] || eval "$(conda shell.bash hook 2>/dev/null)" || true; }
  while [ "${CONDA_SHLVL:-0}" -gt 0 ]; do conda deactivate || break; done
fi
""")
                f.write(f"""
export CLOUD=False 
/data/software/conda_envs/scrna_envs/cloudreport/miniconda/envs/py310/bin/python \\
   /public/scRNA_works/pipeline/scRNA-seq_further_analysis/further_analysis_html/scRNA_subCluster_report/scRNA_Manualanno_report.py -i {output} --program_num {xiangmuhao}  \\
--reduct2 {reduct} \\
--groupby {newseurat_col}  \\
--marker_test presto \\
--reference {ref_dir} 
 """)

        print(f"脚本 {out_script} 已生成")
        db_update_bg = self.pjif  
        db_update_bg['species'] = species
        db_update_bg['custom_ref'] = custom_ref
        self.update_info_bag = db_update_bg