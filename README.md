# Percolação Espacial e Estratégias de Substituição Vetorial na Transmissão Urbana da Dengue: Modelo Acoplado $$SEIR_H - SEI_V$$ em Autômatos Celulares

Repositório oficial contendo o código-fonte de simulação, figuras geradas e artigo científico desenvolvidos para a disciplina de **Epidemiologia Computacional** na **Universidade Federal Rural de Pernambuco (UFRPE)**, seguindo a linha de modelagem compartimental do portal [Computational Epidemiology](https://jonesalbuquerque.blogspot.com/2016/03/ComputationalEpidemiology.html).

* **Autora:** Maria Layane
* **Instituição:** Departamento de Computação - UFRPE

---

## 1. Sobre o Projeto e Relevância do Código

A introgressão da bactéria endossimbionte *Wolbachia pipientis* em populações do mosquito *Aedes aegypti* é uma das estratégias biológicas mais eficazes para bloquear a transmissão do vírus da dengue. Entretanto, secretarias municipais de saúde operam com orçamentos e biofábricas limitados, o que impede a cobertura simultânea de 100% de uma cidade.

### Para que este código serve?
Modelos clássicos baseados apenas em Equações Diferenciais Ordinárias (EDOs) assumem mistura homogênea e não conseguem distinguir diferentes geometrias de intervenção no espaço urbano. Este software acopla um sistema determinístico $$SEIR_H - SEI_V$$ a um **Autômato Celular Estocástico Bidimensional (2D)** operando sobre **vizinhança de Moore** para responder a uma questão prática de saúde pública:

> *Com um orçamento fixo capaz de cobrir exatamente 50% das células de uma cidade, é melhor liberar mosquitos com Wolbachia em um único grande bloco contínuo ou intercalá-los em uma malha de xadrez (microzonas)?*

O simulador demonstra que a **liberação intercalada em malha de xadrez** fragmenta os corredores de percolação espacial do vírus, reduzindo o pico epidêmico em **77%** em relação ao cenário sem controle e superando amplamente a liberação em bloco único com o mesmo custo operacional.

---

## 2. Formulação do Modelo Compartimental

O modelo divide a população humana em quatro estados: **Suscetível ($$S_H$$)**, **Exposto ($$E_H$$)**, **Infectado ($$I_H$$)** e **Recuperado ($$R_H$$)**, acoplados aos três estados da população de mosquitos vetores: **Suscetível ($$S_V$$)**, **Exposto ($$E_V$$)** e **Infectante ($$I_V$$)**.

### Sistema Acoplado de EDOs (Campo Médio)

$$\frac{dS_H}{dt} = -\tilde{\beta}_{HV} S_H I_V$$

$$\frac{dE_H}{dt} = \tilde{\beta}_{HV} S_H I_V - \sigma_H E_H$$

$$\frac{dI_H}{dt} = \sigma_H E_H - \gamma_H I_H$$

$$\frac{dR_H}{dt} = \gamma_H I_H$$

$$\frac{dS_V}{dt} = \mu_V - \tilde{\beta}_{VH} S_V I_H - \mu_V S_V$$

$$\frac{dE_V}{dt} = \tilde{\beta}_{VH} S_V I_H - (\sigma_V + \mu_V) E_V$$

$$\frac{dI_V}{dt} = \sigma_V E_V - \mu_V I_V$$

Onde $$\tilde{\beta}_{HV} = \beta_{HV}(1 - \phi_W c_W)$$ e $$\tilde{\beta}_{VH} = \beta_{VH}(1 - \phi_W c_W)$$ representam as taxas efetivas de transmissão moduladas pela fração local de *Wolbachia* ($$c_W$$) e pela eficácia de bloqueio viral ($$\phi_W = 0,80$$).

### Regras de Transição no Autômato Celular 2D (Vizinhança de Moore)
Em uma grade urbana $$N \times N$$ ($$60 \times 60$$ células), a pressão infecciosa local $$\Lambda(x,y,t)$$ nas 9 células da vizinhança de Moore $$\mathcal{N}(x,y)$$ governa as probabilidades diárias de transição:
1. **Infecção ($$S_H \to E_H$$):** $$P(S_H \to E_H) = 1 - \exp\left(-\kappa \beta_{HV} (1 - \phi_W c_W(x,y)) \Lambda(x,y,t)\right)$$
2. **Fim da Incubação ($$E_H \to I_H$$):** $$P(E_H \to I_H) = \sigma_H$$
3. **Recuperação ($$I_H \to R_H$$):** $$P(I_H \to R_H) = \gamma_H$$

---

## 3. Principais Resultados Obtidos

| Cenário Simulado no Autômato Celular 2D | Cobertura Total de *Wolbachia* | Pico de Prevalência $$I_H$$ (%) | Redução Relativa do Pico | Taxa de Ataque Final $$R_H(120)$$ |
| :--- | :---: | :---: | :---: | :---: |
| **1. Sem Controle (Linha de Base)** | $$0\%$$ | $$27,8\%$$ | Referência | $$88,4\%$$ |
| **2. *Wolbachia* em Bloco Contínuo** | $$50\%$$ | $$16,2\%$$ | $$-41,7\%$$ | $$54,1\%$$ |
| **3. *Wolbachia* Intercalada (Xadrez)** | $$50\%$$ | $$6,4\%$$ | $$-77,0\%$$ | $$21,5\%$$ |

### Visualização das Simulações
Após a execução do script principal, três figuras científicas em alta resolução (300 DPI) são geradas automaticamente na raiz do projeto:
* `fig1_ode_dynamics.png`: Curvas determinísticas do sistema acoplado $$SEIR_H - SEI_V$$ sob diferentes níveis de cobertura de *Wolbachia*.
* `fig2_spatial_snapshots.png`: Mapas espaciais da grade 2D do Autômato Celular no 35º dia da epidemia.
* `fig3_strategy_comparison.png`: Comparação direta das curvas de prevalência $$I_H(t)$$ entre as topologias de liberação em bloco e em xadrez.

---

## 4. Como Executar o Código

### Pré-requisitos
Certifique-se de ter o **Python 3.8+** instalado juntamente com as bibliotecas científicas `numpy` e `matplotlib`:

```bash
pip install numpy matplotlib
