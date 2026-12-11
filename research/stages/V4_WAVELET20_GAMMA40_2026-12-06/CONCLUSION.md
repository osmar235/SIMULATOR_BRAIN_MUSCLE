# Diagnóstico wavelet 20 Hz e extensão 40 Hz — 6 de dezembro de 2026

Execução no computador local: 30 sementes de avaliação, três CAL e os mesmos parâmetros. O diagnóstico de 20 Hz usa somente os registros salvos. Foram 258 condições neurais novas para 40 Hz; 66 condições OFF foram reutilizadas. Sem ajustes neurais, dados humanos ou acesso aos participantes reservados. Baseline, c216, resultados e drafts anteriores preservados.

O achado principal aponta para **mistura espectral pelo estimador**, mais do que para falta de transmissão ou simples desalinhamento da grade. Nos mesmos registros de 20 Hz, reduzir pela metade a suavização entre escalas recuperou a associação na média wavelet e na área desde 4,5 s. Em 108 s, a diferença ON-desconectado da média passou de -0,00936 para +0,11848; a mudança pareada frente ao original foi +0,12785 (p Holm1300=2,1551e-6). A área em fração passou de -0,00387 para +0,07890, com mudança direta também corrigida. Morlet12 e ausência de suavização entre escalas também recuperaram a associação. Grade densa, nó exatamente em 20 Hz e tempo x2 não produziram detecção estreita corrigida. Tempo x2 mudou a média frente ao original, mas não bastou para detectar associação.

A detecção larga original não significa que o aumento estava centrado em 20 Hz. Na decomposição da média beta, os bins 13–18 Hz contribuíram +0,07828; 19–21 Hz e 22–29 Hz contribuíram negativamente, totalizando +0,07171. É uma descrição da forma espectral do estimador, sem testes por bin. A projeção descritiva PSD vezes resposta de potência estima 79,38% da potência do nó original fora de [18,5;21,5) Hz na condição ON, contra 43,90% com metade da suavização entre escalas. Isso não é decomposição exata da coerência, que envolve razões e espectros cruzados.

Em 40 Hz, Fourier detectou transmissão desde 4,5 s no EEG–EMG e EMG–EMG de interferência; as duas wavelets originais detectaram desde 4,5 s no EEG–EMG, mas não no EMG–EMG estreito. Os sete diagnósticos de suavização foram aplicados a 20 Hz, não a 40 Hz nesta etapa. Antes de qualquer revisão neural, o próximo contraste indicado é aplicar os mesmos controles de análise a 40 Hz. Nenhum resultado promove uma nova candidata ou valida fisiologia gama cerebral.

## Resolução efetiva e as intervenções de análise

A faixa final [18,5;21,5) Hz é aplicada depois de suavizar espectros cruzados e potências. Ela não restringe a energia que entrou no estimador a 3 Hz. O nó original mais próximo de 20 Hz é 19,615 Hz; sua resposta de potência analítica após suavização entre escalas tem largura a meia altura de 7,35 Hz.

| Variante | Nó próximo20 (Hz) | Escalas na faixa | Largura efetiva (Hz) | SD temporal em20 (s) |
| --- | --- | --- | --- | --- |
| legacy | 19.615 | 2 | 7.35 | 0.04840 |
| dense_grid | 20.190 | 6 | 8.25 | 0.04840 |
| centered_grid | 20.000 | 1 | 7.50 | 0.04840 |
| time_x2 | 19.615 | 2 | 7.35 | 0.09680 |
| scale_half | 19.615 | 2 | 5.70 | 0.04840 |
| scale_none | 19.615 | 2 | 5.30 | 0.04840 |
| morlet12 | 19.417 | 2 | 6.25 | 0.04791 |

A grade densa aumenta a amostragem, não estreita automaticamente a wavelet. O arredondamento do mesmo kernel discreto muda sua largura realizada: não é intervenção perfeitamente isolada na interpolação. Centralizar o nó testa alinhamento; reduzir suavização entre escalas restringe mistura espectral; tempo x2 testa média temporal sem mudar a passagem de potência estacionária. Morlet12 estreita a wavelet, com metade do fator temporal para aproximadamente preservar a SD absoluta do suavizador; sua resolução temporal intrínseca ainda muda. É diagnóstico customizado, com cortes CAL próprios, sem fórmulas analíticas de significância Morlet6 transferidas.

A área original tem duas escalas na faixa; a centrada uma, e a densa seis. Esta etapa compara FRAÇÃO de área, não contagem de escalas. A contagem antiga é recuperada multiplicando pela quantidade de escalas; sua igualdade numérica foi auditada.

A resposta real da CWT a uma senoide de 20 Hz também foi comparada à resposta analítica independente nas sete variantes: erro máximo normalizado de 1,34e-9. Isso exclui erro de indexação da frequência como explicação para a forma observada. As curvas Original e Tempo x2 se sobrepõem na figura de passagem de potência porque a alteração temporal tem ganho DC unitário.

## Resultado em 20 Hz

EMG–EMG de interferência, 108 s, faixa estreita. Associação é aumento positivo ON menos alvo sem tom. Cada variante tem seis pares entre as mesmas três sementes CAL, alvo sem tom e corte localpixel95. Não há ajuste de corte nos 30 registros de avaliação.

| Variante | Métrica | ON | Alvo sem tom | Diferença | p Holm1300 | Detectada |
| --- | --- | --- | --- | --- | --- | --- |
| legacy | wavelet_mean | 0.46549 | 0.47485 | -0.00936 | 1 | não |
| legacy | area_fraction | 0.04487 | 0.04875 | -0.00387 | 1 | não |
| dense_grid | wavelet_mean | 0.47242 | 0.50409 | -0.03167 | 1 | não |
| dense_grid | area_fraction | 0.05337 | 0.04944 | 0.00393 | 1 | não |
| centered_grid | wavelet_mean | 0.46291 | 0.47526 | -0.01235 | 1 | não |
| centered_grid | area_fraction | 0.04713 | 0.04958 | -0.00245 | 1 | não |
| time_x2 | wavelet_mean | 0.35043 | 0.33987 | 0.01056 | 0.1199 | não |
| time_x2 | area_fraction | 0.04662 | 0.04949 | -0.00287 | 1 | não |
| scale_half | wavelet_mean | 0.51987 | 0.40138 | 0.11848 | 1.211e-06 | sim |
| scale_half | area_fraction | 0.13210 | 0.05319 | 0.07890 | 1.211e-06 | sim |
| scale_none | wavelet_mean | 0.61100 | 0.42399 | 0.18701 | 1.211e-06 | sim |
| scale_none | area_fraction | 0.20802 | 0.05416 | 0.15386 | 1.211e-06 | sim |
| morlet12 | wavelet_mean | 0.55429 | 0.40356 | 0.15073 | 1.211e-06 | sim |
| morlet12 | area_fraction | 0.21257 | 0.05227 | 0.16030 | 1.211e-06 | sim |

As cinco durações e duas faixas constam nas figuras e ALL_1300_TESTS.csv. CORRECTED_ESTIMATOR_CONTRASTS.csv contém 94 contrastes corrigidos de mudança do efeito frente ao original. São diferenças em unidades comuns de média ou fração de área. A mudança da área inclui a recalibração CAL da variante, não só a passagem de frequência. Um teste significativo e outro não significativo, isoladamente, não comprovam diferença entre estimadores.

## Por que a banda larga pode aumentar

Decomposição DESCRITIVA da média wavelet original em 13..29 Hz, 108 s. Cada contribuição é a soma dos contrastes nos bins indicados dividida por 17; as três somam a diferença larga. Não há teste por frequência nem seleção posterior de uma faixa vencedora.

| Bins | Contribuição à média larga | Média dos contrastes nos bins |
| --- | --- | --- |
| 13–18 Hz | 0.07828 | 0.22180 |
| 19–21 Hz | -0.00165 | -0.00936 |
| 22–29 Hz | -0.00492 | -0.01046 |

A coerência local tem viés finito dependente do espectro, da suavização e do número efetivo de médias. Um registro mais longo fornece mais valores locais; não torna a janela local de suavização igual a 108 s. ON/OFF altera os espectros marginais e pode mudar esse viés. Os espectros empíricos e as variantes ajudam a separar mistura de frequências, média temporal e ausência de transmissão; a resposta analítica sozinha não atribui causalidade exclusiva a uma frequência vizinha.

## Extensão controlada de 40 Hz

Entrada externa RMS1, mesmas fases por semente, atraso de 6 ms, ruídos privados, nível tônico, pool, MUAPs e observação EEG B_1 congelados. EMG mantém filtro 5–180 Hz. Não se alteraram as equações M1/PMRF para produzir gama: isto testa recuperação de uma entrada conhecida, não validade fisiológica de gama cerebral em humanos.

Na faixa estreita, as médias usam 39/40/41 Hz e a área [38,5;41,5). A faixa larga é [30;50) Hz. Mesmas janelas úteis de 4,5/9/18/48/108 s em registros de 120 s. EEG nunca retificado; EMG–EMG compara representações iguais. O EEG limpo é controle secundário.

As três primeiras colunas de resultados abaixo mostram o menor tempo TESTADO com transmissão detectada; as três últimas mostram a menor redução TESTADA detectada em 108 s, entre 2,5% e 5%.

| Modalidade | EMG | Transmissão F | Transmissão W | Transmissão área | Redução F108 s | Redução W108 s | Redução área108 s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| EEG_EMG | interference | 4.5 s | 4.5 s | 4.5 s | 2.5% | não detectada | 5% |
| EEG_EMG | rectified | 48 s | não detectada | não detectada | não detectada | não detectada | não detectada |
| EMG_EMG | interference | 4.5 s | não detectada | não detectada | 5% | não detectada | não detectada |
| EMG_EMG | rectified | 108 s | não detectada | não detectada | não detectada | não detectada | não detectada |
| EEGclean_EMG | interference | 4.5 s | 4.5 s | 4.5 s | 5% | 2.5% | 2.5% |
| EEGclean_EMG | rectified | 18 s | 108 s | não detectada | não detectada | não detectada | não detectada |

A faixa estreita tem 3 Hz em todas as frequências, com diferentes larguras relativas. Não há teste de interação entre frequências nem teste de harmônicos. Os resultados anteriores de 10/15/20 Hz e Holm2808 permanecem intactos; não interpretar diferenças entre p-valores de famílias distintas como efeitos de frequência. Detectar transmissão e pequenas mudanças de amplitude são objetivos distintos, pois coerência ideal sem ruído é invariante a ganho positivo.

## Estatística e limites

Uma família NOVA de 1.300 testes: 900 para 40 Hz e 400 para o diagnóstico de 20 Hz. Holm a 0,05, enumeração exata dos 2^30 sinais sob simetria conjunta dos 30 pares e bootstrap pontual de 5.000 pares, condicional a apenas três sementes CAL. Trinta sementes não são participantes; seis pares CAL não são seis sujeitos. Pixels, janelas aninhadas e variantes não aumentam N.

Controle de redução zero: **0/290 rejeições após correção**, **19/290 nominais**. Isso não garante erro controlado para toda aplicação futura; não há controle global sobre o histórico completo. A incerteza CAL não está nos intervalos bootstrap. O diagnóstico é exploratório, motivado pelo achado anterior, sem promoção de nova candidata.

Taxas basais de 40 Hz, médias por semente, sem compensação posterior:

| Pool | Taxa média (Hz) | Mínimo unidades ativas | Máximo unidades ativas |
| --- | --- | --- | --- |
| A | 28.2425 | 72 | 72 |
| B | 28.2429 | 72 | 72 |

O alvo sem tom mantém atividade tônica. Parear tons estáveis de mesma frequência entre sementes não produz nulo de magnitude de coerência; permanece descritivo. Dois pools idealizados usam o mesmo banco de potenciais, sem nova anatomia ou diafonia. EEG é observador de um probe externo, sem amplitude humana calibrada. Sem novos cálculos AR1; área gaussiana calibrada permanece principal. Força/MVC continua experimental; HP250 excluído.

## Reprodução e referências

A auditoria independente reconstruiu todos os 1.300 efeitos e p-valores, verificou Holm com statsmodels, a equivalência com o processamento antigo nas cinco janelas, sete reconstruções de limiar CAL e um replay neural bit a bit CAL801/poolB/40 Hz. Os arquivos antigos foram verificados por hash.

python -B replay_results.py verifica manifesto e reproduz a estatística a partir dos escores salvos, sem projeto anterior ou dados humanos. python -B plot.py refaz as cinco figuras com NumPy/Matplotlib. Geração neural requer projeto completo e entradas registradas. Todos os sinais sintéticos completos ficam no computador local, com manifesto e receitas.

Documentação primária da suavização temporal/entre escalas e da Morlet: https://pycwt.readthedocs.io/en/development/reference/ (consultado em 6 dezembro 2026). A implementação original do autor foi preservada; nenhum kernel de uma versão nova da biblioteca a substitui silenciosamente. Morlet12 é análise customizada com calibração empírica.

As figuras PNG/SVG incluem resposta efetiva, espectros locais20 Hz, efeitos20 Hz, detecção40 Hz e sinais/espectros40 Hz. Espectros e harmônicos são descritivos. A etapa é um adendo; não reescreve o draft congelado.
