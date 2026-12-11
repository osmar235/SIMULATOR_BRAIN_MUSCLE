# Fourier e Morlet com resolução e média equivalentes — 6 de dezembro de 2026

**A transmissão de 20 e 40 Hz foi recuperada pela Morlet ajustada desde 4,5 s, assim como por Fourier Hann, no EMG–EMG de interferência.** As decisões dos dois estimadores coincidiram em 80/80 comparações da matriz (associação, reduções e controle zero, nas duas faixas). Isso descreve decisões neste conjunto e nesta família de testes; não é estimativa de poder de 100% nem prova formal de equivalência estatística.

Não alteramos o modelo neural: apenas o estimador e sua ordem de média. Foram usadas as mesmas 30 sementes, registros e janelas 4,5/9/18/48/108 s. Baseline, c216, arquivos anteriores e drafts permanecem intactos. Sem nova simulação neural, dados humanos, ajuste fisiológico ou acesso aos participantes reservados.

## O que mudou nesta comparação

Antes, Fourier calculava a razão da média de espectros cruzados/autoespectros ao longo dos segmentos; a wavelet original resumia a média de coerências locais já normalizadas. Também tinham larguras espectrais muito diferentes. Agora os dois estimadores acumulam os espectros nas MESMAS posições e com os MESMOS pesos antes da razão:

C(f)=|sum_j X_j(f)*conj(Y_j(f))|² / [sum_j|X_j(f)|² sum_j|Y_j(f)|²].

A Morlet desta etapa é um **banco customizado com resolução absoluta fixa**, com envelope gaussiano sigma=0.188063195 s e centro exato em cada frequência. O número de ciclos varia: w0(20)=23.632718, w0(40)=47.265436. Não é a CWT original Morlet 6 de resolução relativa constante nem uma alteração fisiológica. Não há suavização entre escalas. São usadas as mesmas frequências inteiras nas médias.

A comparação removeu conjuntamente diferenças de largura e de média/normalização. Ela não estima separadamente a contribuição causal de cada mudança. O resultado anterior de não detecção em 40 Hz continua válido para seu estimador original; nenhum escore histórico foi sobrescrito.

## Como a equivalência foi verificada

| Propriedade | Fourier Hann | Morlet ajustada |
| --- | --- | --- |
| ENBW (Hz) | 1.500000000 | 1.500000000 |
| Largura a meia altura (Hz) | 1.440583 | 1.409156 |
| RMS temporal do envelope de energia (s) | 0.141448 | 0.132981 |

Igualamos exatamente a largura equivalente de ruído (ENBW), calculada por fs*sum(w²)/sum(w)², ao valor da Hann de 1 s. Sigma foi resolvido matematicamente, sem utilizar CAL ou os resultados de avaliação. Os kernels não são idênticos: a FWHM difere aproximadamente 2,2% e a dispersão temporal de energia aproximadamente 6%. Não chamamos isso de equivalência completa de todas as propriedades dos filtros.

As posições de média são 0,5/1,5/... s do intervalo útil;4,5 s usa o mesmo segmento final com sobreposição de 0,5 s do protocolo anterior. Para cada duração, os dois estimadores usam exatamente os mesmos centros e pesos. A diferença máxima do número efetivo de médias, sob ruído branco, foi0.0555%. O suporte gaussiano±6sigma usa os guardas já existentes, sem adicionar novos centros de média; a forma temporal dos dois filtros continua diferente.

| Tempo útil (s) | Espectros | K efetivo Hann | K efetivo Morlet | Média nula Hann | Média nula Morlet |
| --- | --- | --- | --- | --- | --- |
| 4.5 | 5 | 4.945055 | 4.942310 | 0.199510 | 0.199255 |
| 9 | 9 | 9.000000 | 8.999988 | 0.110660 | 0.110533 |
| 18 | 18 | 18.000000 | 17.999975 | 0.054870 | 0.054973 |
| 48 | 48 | 48.000000 | 47.999932 | 0.021150 | 0.021205 |
| 108 | 108 | 108.000000 | 107.999845 | 0.009488 | 0.009463 |

O controle nulo usou 4.096 pares complexos próprios por duração, gerados pela matriz de correlação dos tapers, com semente fixa. Esse é controle de coeficientes brancos, não AR1, dados humanos ou cálculo de significância da área. A caracterização de K não pressupõe independência dos segmentos nos dados musculares coloridos; a inferência usa as 30 sementes.

## Controle de identidade gaussiana

Uma Fourier janelada por uma gaussiana e uma Morlet com o mesmo kernel são algebraicamente equivalentes. A implementação calculou coeficientes por produto interno e, independentemente, por convolução FFT em todos os registros. O maior erro relativo foi3.47e-15.

Essa identidade é esperada por construção e não constitui uma validação independente ou vitória da wavelet. A comparação efetiva é entre Hann e Morlet gaussiana com ENBW/média equivalentes, cujas formas ainda diferem. A checagem de coeficientes serve para afastar erro de implementação.

## Detecção de transmissão e pequenas reduções

Faixa estreita nos bins 19/20/21 e 39/40/41. Colunas mostram o menor tempo TESTADO com diferença positiva corrigida; não são limites contínuos de duração nem recomendações universais.

| Tom (Hz) | Faixa | Estimador | Transmissão | Redução 5% | Redução 2,5% |
| --- | --- | --- | --- | --- | --- |
| 20 | focused | Fourier_Hann | 4.5 s | 18 s | 108 s |
| 20 | focused | Morlet_matched | 4.5 s | 18 s | 108 s |
| 40 | focused | Fourier_Hann | 4.5 s | 48 s | 108 s |
| 40 | focused | Morlet_matched | 4.5 s | 48 s | 108 s |

A transmissão foi detectada desde 4,5 s pelos dois métodos nas duas frequências. Na faixa estreita, ambos detectaram 5% desde 18 s em 20 Hz e desde 48 s em 40 Hz; 2,5% foi detectado em 108 s nas duas frequências. A tabela completa das faixas estreita e larga está em EVIDENCE_LEDGER.json e ALL_240_TESTS.csv.

Efeitos de transmissão em 108 s:

| Tom (Hz) | Faixa | Estimador | ON | Alvo sem tom | Diferença |
| --- | --- | --- | --- | --- | --- |
| 20 | focused | Fourier_Hann | 0.778983 | 0.009200 | 0.769783 |
| 20 | focused | Morlet_matched | 0.777279 | 0.009082 | 0.768197 |
| 40 | focused | Fourier_Hann | 0.538690 | 0.010275 | 0.528415 |
| 40 | focused | Morlet_matched | 0.536988 | 0.010414 | 0.526574 |

Os espectros ajustados recuperam a vizinhança do tom enquanto as curvas locais Morlet 6 anteriores aparecem apenas como contexto descritivo. Não foram feitos testes de localização por frequência ou novos testes entre20 e 40 Hz.

## Diferenças entre estimadores

| Tom (Hz) | Tempo (s) | Faixa | Contraste | Efeito Hann-Morlet | p Holm240 |
| --- | --- | --- | --- | --- | --- |
| 20 | 108 | focused | association | 0.0015859 | 0.0181494 |
| 40 | 108 | focused | association | 0.0018403 | 0.0139565 |

Foram detectadas duas pequenas diferenças na associação estreita em 108 s, a favor do escore Hann: aproximadamente 0,00159 em 20 Hz e0,00184 em 40 Hz, na escala de coerência 0–1. Não houve contraste direto de reduções significativo após correção. Mesmas decisões não demonstram identidade estatística nem superioridade universal. A forma residual dos kernels pode produzir diferenças pequenas mesmo com a mesma ENBW.

**A correção desta etapa é NOVA: Holm240.** Os efeitos e p-valores brutos Fourier reproduzem os registros anteriores, mas rótulos de significância podem mudar porque as famílias antigas eram maiores. Não atribuir essa eventual mudança de rótulo a melhora do Fourier, novo dado ou ajuste neural. As correções históricas Holm400/1300/2808 continuam intocadas.

## Estatística e limites

A família inclui 40 associações, 80 reduções, 40 controles zero e 80 contrastes diretos, totalizando 240. Testes exatos dos 2^30 sinais sob simetria conjunta dos 30 pares; bootstrap 5.000 pareado com intervalos pontuais. Janelas, frequências e faixas são dependentes e não aumentam N. Não há controle global 5% sobre todo o histórico ou confirmação em novas sementes.

Controles de redução zero: **0/40 rejeições corrigidas e 0/40 nominais**. Isso não prova erro controlado para qualquer conjunto futuro. CAL 801–803 e seus seis pareamentos ON/OFF foram usados apenas para verificação de escores e caracterização do fundo; não determinaram sigma, limiares ou testes de avaliação. Não há área significativa ou corte de pixels nesta comparação. A hipótese de área calibrada permanece uma questão distinta, não foi substituída silenciosamente por esta média.

A conclusão é sobre a mensuração de probes externos estacionários de 20/40 Hz nos EMGs sintéticos. Não valida frequências cerebrais intrínsecas M1/PMRF, amplitudes humanas, anatomia, força/MVC ou superioridade geral em sinais não estacionários. A Morlet ajustada sacrifica parte da resolução temporal original para estreitar a resolução espectral. A área wavelet e a vantagem potencial de localização temporal exigem desenhos próprios. Nenhuma candidata foi promovida; força/MVC permanece experimental.

## Auditoria e reprodução

A auditoria preservou1165 arquivos anteriores por hash, verificou as 66 matrizes de coeficientes e seus sinais originais contra os manifestos, reconstruiu 16 casos independentemente e refez todos os 240 efeitos/p-valores/Holm por implementação independente. Fourier Hann reproduziu os escores originais nas 30 sementes, condições, faixas e cinco janelas. Não foi necessário gerar novos sinais neurais.

python -B replay_results.py reproduz estatística e manifesto com Python/NumPy. python -B plot.py refaz cinco figuras apenas com os dados compactos do pacote e NumPy/Matplotlib. Para reconstruir coeficientes a partir dos sinais, run_all.py requer o projeto e as entradas registradas; os caches completos ficam localmente com hashes e receitas. O ZIP não duplica todos os EMGs sintéticos originais nem contém dados humanos.

Referências primárias: [normalização espectral/ENBW, SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.periodogram.html), [análise espectral, SciPy](https://docs.scipy.org/doc/scipy/tutorial/signal.html), [família Morlet e CWT, PyCWT](https://pycwt.readthedocs.io/en/development/reference/). Consultadas em 6 de dezembro de 2026. A Morlet de resolução fixa e a nova ordem de média estão explicitamente descritas aqui; os módulos originais do projeto foram preservados.

Figuras: 01 resolução;02 espectros e transmissão;03 decisões e sensibilidade;04 concordância e diferenças pareadas;05 controles de média. Os contrastes dependem deste protocolo e não substituem as validações humanas anteriores.
