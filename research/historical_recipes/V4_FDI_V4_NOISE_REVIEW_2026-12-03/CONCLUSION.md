# Revisão conjunta de taxa, variabilidade, ruído e heterogeneidade V4

03/12/2026. Trabalho executado no computador do pesquisador, em ramo separado.
**Há uma candidata melhor para estes sete participantes de desenvolvimento.
Isso ainda não resolve a validação fisiológica externa nem o HOLD da força.**

## Por que uma curva azul, um ponto azul e duas curvas laranjas?

O gráfico anterior agregava CV em intervalos de taxa de disparo, para quatro
grupos: V4 original, V4 pareado em taxa alta, MyoGen original e MyoGen pareado.
O V4 pareado tinha todas as unidades elegíveis no intervalo 24–32 Hz. Assim,
produzia um único ponto azul, agregando unidades de 12 sementes. Não era uma
única unidade motora, uma curva ausente ou falha de simulação. Os outros três
grupos ocupavam vários intervalos e produziam curvas. A nova figura
`01_LEGENDA_EXPLICADA.png` distingue configurações por marcador e traçado.
O pareamento em ~28 Hz era um controle computacional entre modelos;
estes dados humanos de baixa força não sustentam validação naquela faixa.

## Dados e análise preservados

Somente Cabral2024 FDI ID01–ID07, PRE e POST, com pesos iguais por pessoa/fase.
São 35 unidades exportadas por fase, 70 observações, não 70 pessoas.
Tarefa de força variável em torno de 5% MVC, sem trajetória ou limiares humanos
exportados. A janela principal tem 20 s centrais; a sensibilidade humana, 28 s
centrais. Na simulação, usam-se 4–24 s e 1–29 s de ensaios nativos de 30 s.
Estes ensaios não são prefixos numéricos exatos dos ensaios antigos de 120 s.

Os campos de disparos ID08–ID13 não foram solicitados. WAY P7–P12 e a base
antiga ADM/FDI excluída não foram usados. As 174 observações públicas associadas
ao MyoGen não entraram no ajuste. As estatísticas anteriores desses modelos
aparecem apenas na figura explicativa da legenda, sem novas simulações MyoGen.

Objetivo registrado antes dos testes: quantis de taxa e CV, mais CV condicionado
à taxa, com pesos por participante. A taxa é 1/média do ISI; CV usa ddof=1.
Nenhuma seleção por EMG, coerência, aparência da curva ou participantes reservados.
Os pesos do erro são escolhas de engenharia declaradas, não medidas fisiológicas.

## O que foi escolhido

324 configurações × 3 realizações = 972 saídas de calibração. Comparações:
somente tônico; ruído+tônico; grade completa incluindo limiares e heterogeneidade
de amplitude privada. A seleção favorece simplicidade entre perdas próximas.

| Parâmetro | Original | Candidata c216 |
|---|---:|---:|
| Nível tônico, unidade do modelo | 2.022279496 | 2.4 |
| RMS privado médio quadrático do pool | 0.20 | 0.20 |
| Correlação temporal OU | 20 ms | 5 ms |
| Perfil de limiares, potência p | 1 | 0.5 |
| Heterogeneidade extra de amplitude h | 0 | 0 |
| Extremos dos limiares | −55/−40 mV | −55/−40 mV |

O perfil passa de linear para raiz quadrada na posição ordenada das unidades,
mantendo os extremos. Mais unidades ficam próximas do extremo de maior limiar.
Isso não é uma estimativa dos limiares de recrutamento humanos: não há esses
limiares nos dados exportados. Não alteramos Rm, tau_m, refratariedade,
adaptação, fontes M1/PMRF ou banco físico de potenciais de ação do EMG.

O ganho fracionário compartilhado EPS permaneceu fixo. Seu coeficiente absoluto
segue EPS × tônico: passou de 0.05 para ~0.059339. Portanto, não atribuir todo
o ganho exclusivamente à distribuição de limiares ou ao OU. A comparação de
famílias mostra as contribuições combinadas e suas limitações.

Não houve suporte para adicionar amplitudes de ruído diferentes entre unidades
na família testada (h=0 foi escolhido). Isso não significa ausência de
heterogeneidade biológica. O tau=5 ms é um parâmetro efetivo ajustado às
estatísticas; não foi medido no humano. Encurtar a correlação modifica o espectro
da entrada privada, mesmo mantendo seu RMS. Não adicionamos ruído diretamente
ao EMG para obter concordância.

## Resultados após congelamento

A candidata c216 e o controle c136 (ruído+tônico, limiares lineares) foram
congelados antes de 24 ensaios adicionais: duas configurações × 12 sementes,
30 s cada. O original foi reutilizado dos ensaios nativos anteriores.
As sementes históricas verificam estabilidade estocástica; não são nova coorte.

| Medida, janela de 20 s | Original | Só ruído+tônico | Candidata |
|---|---:|---:|---:|
| Média das medianas de taxa por semente, Hz | 7.682 | 10.572 | 10.481 |
| Média das medianas de CV por semente | 0.488 | 0.338 | 0.338 |
| Erro de taxa normalizado | 1.799 | 1.169 | 0.900 |
| Erro de variabilidade normalizado | 1.805 | 1.258 | 1.270 |
| Erro conjunto normalizado | 1.802 | 1.214 | 1.085 |

Redução do erro conjunto: **39.79%**, com melhora nas 12/12 sementes. Na janela
de 28 s: **39.78%**. A grade completa melhora principalmente a distribuição de
taxas em relação ao controle de ruído; a componente de variabilidade desse
controle é ligeiramente melhor (1.258 versus 1.270). Os dois critérios não
devem ser confundidos com um único CV mediano.

Nos humanos, as médias das medianas por pessoa são PRE 10.684 Hz/CV 0.367 e
POST 11.535 Hz/CV 0.270. A candidata é um único perfil para as duas fases;
não explica nem simula a aprendizagem PRE→POST.

Validação interna leave-one-person-out entre as sete pessoas: escolher em seis
e avaliar na outra melhora o erro conjunto em **6/7**. ID05 piora **11.96%**.
No fold ID05, a seleção treinada sem ela é c279; nos outros seis, c216.
Esse teste é interno à coorte de desenvolvimento. Não substitui a avaliação
futura dos seis participantes reservados e não serve para promover o baseline.

## Diferenças que permanecem

| Faixa de taxa | CV humano, equilibrado por pessoa | Original | Candidata |
|---|---:|---:|---:|
| 4–8 Hz | 0.686 | 0.517 | 0.391 |
| 8–12 Hz | 0.438 | 0.463 | 0.347 |
| 12–16 Hz | 0.259 | 0.401 | 0.277 |

O ganho é conjunto, não uniforme: a candidata aproxima 12–16 Hz e piora a
concordância condicional nas taxas menores. A alta variabilidade de algumas
unidades humanas (~0.7–1.0) não é reproduzida. Nas 12 sementes, o CV mediano
da candidata ocupa apenas 0.330–0.347; a variação humana é muito maior.
Isso é uma limitação de um perfil fixo/mesma tarefa sintética, não uma prova
de que uma base humana está errada. Não eliminamos unidades de CV alto.

O modelo mantém 72 unidades elegíveis, mas a decomposição experimental exporta
somente 3–7 unidades por participante. Seleção de unidades por decomposição
não está modelada; não inferir recrutamento total, tamanho real do pool ou %MVC
pela comparação. A força variável observada também pode contribuir para os
intervalos longos; sua trajetória não está disponível para separar esse efeito.

## Conclusão e próxima decisão científica

Recomendo c216 como **candidata congelada para testes**, preservando o original.
A melhora conjunta e a estabilidade nas sementes são consistentes, mas não
constituem demonstração de superioridade fisiológica sobre MyoGen nem validação
do cérebro, das conexões descendentes ou da mecânica. M1/PMRF não foram ajustados.
A aparência plausível do EMG não é critério de validação.

Antes de usar esta candidata no artigo como configuração validada, os próximos
testes devem verificar transmissão M1/PMRF e falsos positivos com seus parâmetros
congelados. Os resultados antigos de coerência pertencem às configurações
antigas e não podem ser transferidos automaticamente. A avaliação humana nos
seis reservados permanece pendente; não refinar usando seus futuros resultados.
Força continua experimental e o HOLD fisiológico global permanece explícito.

## Integridade e reprodução

2.251 hashes de entrada preservados; master e 57 módulos originais conferidos.
Paridade exata do acelerador com o loop original para baselines 65/78 e dois
extremos da grade, incluindo estados finais. OU completo das 72 unidades
reproduzido nos dois baselines. Sem fastmath e sem instalar dependências.
5.184 verificações de métricas unidade×janela e as 70 observações humanas
anteriores conferidas; 972 saídas com escores reconstruídos e 21 seleções
internas reproduzidas. Replay exato de três configurações e dois ensaios finais
(10 arrays). Ver `VERIFICATION.json`, `READ_AUDIT.json`, `OUTPUT_MANIFEST.json`
e `../reproduce_v4_fdi_noise_review.ps1`.

Figuras: `01_LEGENDA_EXPLICADA.png`, `02_TAXA_VARIABILIDADE.png`,
`03_SELECAO_ESTABILIDADE.png`, `04_SINAIS_CANDIDATO.png`.
