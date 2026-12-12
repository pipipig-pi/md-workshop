"""Adapt the bundled Jicun Li script to run in two checked stages."""

from pathlib import Path
import re


REFERENCE = Path(__file__).with_name("mmpbsa_reference.bash")

# APBS 3.4 can leave a partial output. The upstream AWK treats missing values
# as zero, so require all nine named blocks and all atom rows before using them.
APBS_READER = r'''
			cmd=apbs" "Fout".apbs > "Fout".out 2>&1"
			if(system(cmd)!=0) die("APBS failed for "Fout)
			txt=Fout".out"
			delete seen
			while(getline < txt) {
				if(!index($0, "CALCULATION #")) continue
				if(index($0, "("Fout"_com")) { t=1; n=Ncom }
				else if(index($0, "("Fout"_pro")) { t=2; n=Npro }
				else if(index($0, "("Fout"_lig")) { t=3; n=Nlig }
				else continue
				if(index($0, "~VAC)")) t+=10
				if(index($0, "~SAS)")) t+=20
				# mg-auto reports both coarse and fine grids under the same name.
				# Each complete later table replaces the preceding coarse table.
				seen[t]=1
				found=0
				while((getline < txt)>0) {
					if(t<20 && index($0, "Per-atom energies:") \
					|| t>20 && index($0, "Solvent Accessible Surface Area")) { found=1; break }
					if(index($0, "CALCULATION #")) break
				}
				if(!found) die("missing APBS values in block "t" for "Fout)
				for(i=1; i<=n; i++) {
					if((getline < txt)<=0) die("short APBS atom table for "Fout)
					r=t<20 ? $3 : $NF
					if((t<20 && ($1!="Atom" || $2+0!=i-1)) \
					|| (t>20 && ($1!="SASA" || $3!="atom" || $4+0!=i-1)) || r !~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/)
						die("invalid APBS atom row "i" in block "t" for "Fout": "$0)
					if(t<10)       Esol[t%10,i]=r
					else if(t<20)  Evac[t%10,i]=r
					else           Esas[t%10,i]=gamma*r+const/n
				}
			}
			close(txt)
			for(t=1; t<=3; t++)
				if(!seen[t] || !seen[t+10] || !seen[t+20]) die("missing APBS blocks for "Fout)
'''


def adapted_script():
    source = REFERENCE.read_text(encoding="utf-8-sig")

    def replace(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError(f"MM/PBSA 参考脚本版本不匹配。找不到适配位置 {old[:70]}。")
        source = source.replace(old, new)

    # Only stages 2 (TPR parameters) and 3 (APBS/MM) run here. Python invokes
    # the same GROMACS preprocessing steps with an explicit atom-number map.
    source = 'gmx() { "$WB_GMX" "$@"; }\n' + source
    # The workbench already verified both executables and captured their versions.
    start = source.index('str=$($gmx --version')
    stop = source.index('useDH=1;  useTS=1; isCAS=0', start)
    source = source[:start] + source[stop:]
    replace("step=0\t", 'step=$WB_STAGE\t')
    replace("df=0.5\t", 'df=$WB_GRID\t')
    replace("apbs='apbs'", "apbs='bash ./run-tool.bash apbs'")
    replace('if [[ $isCAS -eq 1 ]]; then', 'if [[ $WB_STAGE == 2 ]]; then exit 0; fi\nif [[ $isCAS -eq 1 ]]; then')
    source = source.replace(r'; exit; }', '; exit 1; }')
    source = source.replace('\nrm -f io.mc \\#*\n', '\n')

    replace('resName[resID[i,j]], Tatm[i, j]', 'sprintf("%s/%d/%d/%s", Name[i], n+1, resID[i,j], resName[resID[i,j]]), Tatm[i, j]')
    replace('Npro++; if(Npro==1) Ipro=n', 'ProAtom[++Npro]=$1')
    replace('Nlig++; if(Nlig==1) Ilig=n', 'LigAtom[++Nlig]=$1')
    source = re.sub(r'Ipro\+i-1|i\+Ipro-1', 'ProAtom[i]', source)
    source = re.sub(r'Ilig\+([ij])-1|([ij])\+Ilig-1',
                    lambda match: f'LigAtom[{match[1] or match[2]}]', source)
    source = source.replace('/^ATOM/ {', '/^(ATOM  |HETATM)/ {')
    source = source.replace('if(CHN=" ")', 'if(CHN==" ")')
    start = source.index('\t\tFout=FILENAME', source.index('\t/TITLE/'))
    stop = source.index('\n\t\tNfrm++', start)
    source = source[:start] + '\t\tFout=sprintf("_pid~frame%06d", Nfrm+1)' + source[stop:]
    start = source.index('\t\t\tcmd=apbs" "Fout".apbs')
    stop = source.index('\n\t\t\tPBcom=0;', start)
    source = source[:start] + APBS_READER + source[stop:]
    replace('\tfunction dimAPBS(', '\tfunction die(message) { print message > "/dev/stderr"; exit 7 }\n\n\tfunction dimAPBS(')
    replace("\n'\n\n[[ ! -f \"$qrv\" ]]", "\n' || exit $?\n\n[[ ! -f \"$qrv\" ]]")
    # Preserve AWK failure even though the upstream closing banner follows it.
    replace("' $pdb\necho -e", "' $pdb || exit $?\necho -e")
    return source
