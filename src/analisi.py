
#Tadeen Akhfash Ali Arif

def llegir_fasta(nom_fitxer): #funció que retorna la CDS d'un gen sense salts de línia.
    with open (nom_fitxer,"r") as f:
        seq=f.readlines()
        gen_final =""
        for linia in seq[1:]:
            linia=linia.replace("\n","")
            gen_final+=linia 
        return gen_final


def composicio_GC(gen):
    C_count=gen.count("C")
    G_count=gen.count("G")
    percent_GC=(C_count+G_count)/len(gen)*100
    return percent_GC

def composicio_GC3(gen):
    nt_pos3= gen[2::3]
    C_count=nt_pos3.count("C")
    G_count=nt_pos3.count("G")
    percent_GC3=(C_count+G_count)/len(nt_pos3) * 100
    return percent_GC3


def freq_nt(bases):
    d_nt={}
    freq_A=0
    freq_C=0
    freq_G=0
    freq_T=0
    A_count=bases.count("A")
    freq_A=A_count/len(bases) 

    C_count=bases.count("C")
    freq_C=C_count/len(bases) 

    G_count=bases.count("G")
    freq_G=G_count/len(bases) 

    T_count=bases.count("T")
    freq_T=T_count/len(bases) 

    d_nt["A"]=freq_A
    d_nt["C"]=freq_C
    d_nt["G"]=freq_G
    d_nt["T"]=freq_T

    return d_nt

def desviacio(freqs):
    desv_nt={}
    for i in freqs:
        desv_nt[i]=freqs[i]-0.25 #0.25 = freqüencia esperada si les 4 bases són equiprobables
    return desv_nt
    

def proporcio(longitud_gen,len_CDS):
    proporcio_CDS= len_CDS/longitud_gen
    return proporcio_CDS


## CODI_GENETIC ##
codon_to_amino_acid={} #crear diccionari
codon_to_amino_acid["UUU"]="Phe"
codon_to_amino_acid["UUC"]="Phe"
codon_to_amino_acid["UUG"]="Leu"
codon_to_amino_acid["UUA"]="Leu"
codon_to_amino_acid["CUU"]="Leu"
codon_to_amino_acid["CUC"]="Leu"
codon_to_amino_acid["CUA"]="Leu"
codon_to_amino_acid["CUG"]="Leu"
codon_to_amino_acid["AUU"]="Ile"
codon_to_amino_acid["AUC"]="Ile"
codon_to_amino_acid["AUA"]="Ile"
codon_to_amino_acid["AUG"]="Met"
codon_to_amino_acid["GUU"]="Val"
codon_to_amino_acid["GUC"]="Val"
codon_to_amino_acid["GUA"]="Val"
codon_to_amino_acid["GUG"]="Val"
codon_to_amino_acid["UCU"]="Ser"
codon_to_amino_acid["UCC"]="Ser"
codon_to_amino_acid["UCA"]="Ser"
codon_to_amino_acid["UCG"]="Ser"
codon_to_amino_acid["AGU"]="Ser"
codon_to_amino_acid["AGC"]="Ser"
codon_to_amino_acid["CCU"]="Pro"
codon_to_amino_acid["CCC"]="Pro"
codon_to_amino_acid["CCA"]="Pro"
codon_to_amino_acid["CCG"]="Pro"
codon_to_amino_acid["ACU"]="Thr"
codon_to_amino_acid["ACC"]="Thr"
codon_to_amino_acid["ACA"]="Thr"
codon_to_amino_acid["ACG"]="Thr"
codon_to_amino_acid["GCU"]="Ala"
codon_to_amino_acid["GCC"]="Ala"
codon_to_amino_acid["GCA"]="Ala"
codon_to_amino_acid["GCG"]="Ala"
codon_to_amino_acid["UAU"]="Tyr"
codon_to_amino_acid["UAC"]="Tyr"
codon_to_amino_acid["UAA"]="STOP"
codon_to_amino_acid["UAG"]="STOP"
codon_to_amino_acid["UGA"]="STOP"
codon_to_amino_acid["CAU"]="His"
codon_to_amino_acid["CAC"]="His"
codon_to_amino_acid["CAA"]="Gln"
codon_to_amino_acid["CAG"]="Gln"
codon_to_amino_acid["AAU"]="Asn"
codon_to_amino_acid["AAC"]="Asn"
codon_to_amino_acid["AAA"]="Lys"
codon_to_amino_acid["AAG"]="Lys"
codon_to_amino_acid["GAU"]="Asp"
codon_to_amino_acid["GAC"]="Asp"
codon_to_amino_acid["GAA"]="Glu"
codon_to_amino_acid["GAG"]="Glu"
codon_to_amino_acid["UGU"]="Cys"
codon_to_amino_acid["UGC"]="Cys"
codon_to_amino_acid["UGG"]="Trp"
codon_to_amino_acid["CGC"]="Arg"
codon_to_amino_acid["CGU"]="Arg"
codon_to_amino_acid["CGA"]="Arg"
codon_to_amino_acid["CGG"]="Arg"
codon_to_amino_acid["AGA"]="Arg"
codon_to_amino_acid["AGG"]="Arg"
codon_to_amino_acid["GGU"]="Gly"
codon_to_amino_acid["GGC"]="Gly"
codon_to_amino_acid["GGA"]="Gly"
codon_to_amino_acid["GGG"]="Gly"

def biaix(codo): #quants codons apareixen de cada 
    rna=codo.replace("T","U")
    d_frames={}
    for i in range(0,len(rna)-2,3):
        triplet=rna[i:i+3]
        if triplet in d_frames: #ja s'ha vist abans el triplet?
            d_frames[triplet]+=1 #sí --> es suma 1 
        else:
            d_frames[triplet]=1 #no --> es el primer
    return d_frames

def rscu(recompte):
    d_resultats={}
    for codo in codon_to_amino_acid:
        aa=codon_to_amino_acid[codo] #l'aminoàcid que correspon 
        sinonim_aa=[]
        for c in codon_to_amino_acid:
            if codon_to_amino_acid[c]==aa: #l'aminoàcid que correspon a c es igual que el que correspon a aa? si es el mateix, s'afageix a la llista 
                sinonim_aa.append(c) #guarda els codons sinònims
        total=0 #quantes vegades surt aquell aminoàcid?
        for c in sinonim_aa: #recorre la llista de sinònims
            if c in recompte:
                total+=recompte[c] 
        if total==0: 
            continue #en el cas que no es troba l'aminoàcid al gen es passa al codó següent
        count_c=0 
        if codo in recompte: #quantes vegades surt aquell codó en concret?
            count_c+=recompte[codo]
        rscu_biaix=(count_c*len(sinonim_aa))/total #les vegades que surt el codo en concret*longitud de la llista/total de codons que surten
        d_resultats[codo] = rscu_biaix
    return d_resultats

#Variable c serveix per trobar els sinònims i recorre aquests per sumar-ne les aparicions
#i obtenir el total de l'aminoàcid

def enc(recompte):
    grups={2:[],3:[],4:[],6:[]} # quants codons codifiquen per el mateix aminoàcid. clau=num de codons i valor =llista buida
    for codo in codon_to_amino_acid:
        aa=codon_to_amino_acid[codo] 
        if aa in ["STOP","Met","Trp"]: #STOP no es un aminoàcid i les altres dues tenen un codó
            continue 
        sinonim_aa=[]
        for c in codon_to_amino_acid:
            if codon_to_amino_acid[c]==aa:  
                sinonim_aa.append(c)
        total=0
        for c in sinonim_aa: 
            if c in recompte:
                total+=recompte[c] 
        if  total<=1:
            continue
        suma=0 # es va acumulant els quadrats de la p --> F=(total*suma-1)/(total-1)
        for c in sinonim_aa:
            if c in recompte:
                p=recompte[c]/total
                suma+=p**2
        f=(total*suma-1)/(total-1)
        grups[len(sinonim_aa)].append(f)
    f_2=sum(grups[2])/len(grups[2])
    f_3=sum(grups[3])/len(grups[3])
    f_4=sum(grups[4])/len(grups[4])
    f_6=sum(grups[6])/len(grups[6])
    nc=2 + 9/f_2 + 1/f_3 + 5/f_4 + 3/f_6
    if nc>61: #són 64 combinacions, pero es treuren 3 (codons de l'STOP )
        nc=61
    return nc

"Hem de saber quants aminoàcids hi ha de cada tipus."
"Hi ha 2 codons on cada un codifica per un aa diferent"   
"Hi ha 9 aminoàcids on cada un d'ells es codificat per 2 codons"
"Hi ha 5 aminoàcids on cada un d'ells es codificat per 4 codons"
"Hi ha 1 aminoàcid que es codifcat per 3 codons"
"Hi ha 3 aminoàcids on cada un d'ells es codificat per 6 codons"


def patrons(recompte):
    motius=["AUG","UAA","UAG","UGA"]
    d_patro={}
    for codo in motius:
        if codo in recompte:
            d_patro[codo]=recompte[codo]
        else:
             d_patro[codo]=0
    return d_patro

def traduir(seq):
    rna=seq.replace("T","U")
    proteina=[]
    for i in range(0,len(rna)-2,3):
        codo=rna[i:i+3]
        aa=codon_to_amino_acid[codo]
        if aa=="STOP":
            break
        else:
            proteina.append(aa)
    return proteina

def composicio_aa(proteina):
    d_recompte={}
    for aa in proteina:
        if aa in d_recompte: 
            d_recompte[aa]+=1  
        else:
            d_recompte[aa]=1 
    d_freq_aa={}
    for aa in d_recompte:
        calcul=d_recompte[aa]/len(proteina)
        d_freq_aa[aa]=calcul
    return d_freq_aa



    
       








m_w={"Gly":57.05,"Ala":71.08,"Ser":87.08,"Pro":97.12,"Val":99.13,
        "Thr":101.10,"Cys":103.14,"Leu":113.16,"Ile":113.16,"Asn":114.10,
        "Asp":115.09,"Gln":128.13,"Lys":128.17,"Glu":129.12,"Met":131.19,
        "His":137.14,"Phe":147.18,"Arg":156.19,"Tyr":163.18,"Trp":186.21}

# Masses mitjanes dels residus: https://proteomicsresource.washington.edu/protocols06/masses.php


def pes_molecular(m_w,proteina):
    count_sum=[]
    for aa in proteina:
        weight=m_w[aa]
        count_sum.append(weight)
    pes_total=sum(count_sum)+18.02 #pes de l'aigua
    return pes_total



if __name__ == "__main__": # només s'executa si corres aquest fitxer, no amb import
    nom_fitxer=input("Introdueix el nom del fitxer:")
    gen=llegir_fasta(nom_fitxer)
    print("GC:", composicio_GC(gen))
    print("GC3:", composicio_GC3(gen))
    freqs=freq_nt(gen)
    print("Freqüències:", freqs)
    print("Desviació:", desviacio(freqs))
    recompte=biaix(gen)
    print("Codons:", recompte)
    print("RSCU:", rscu(recompte))
    print("ENC:", enc(recompte))
    print("Patrons:", patrons(recompte))
    proteina=traduir(gen)
    print("Composició aa:", composicio_aa(proteina))
    print("Pes molecular:", pes_molecular(m_w, proteina))












