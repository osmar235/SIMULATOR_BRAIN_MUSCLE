# EEG-EMG e EMG-EMG: resultados da etapa computacional

A execução local foi concluída e auditada. Foram 30 sementes pareadas de avaliação, 3 de calibração e 30 doadores independentes. Foram geradas 225 condições novas do segundo pool (incluindo doadores) e reutilizados 195 registros do primeiro pool. Não houve ajuste da c216, do baseline, de participantes reservados ou de dados humanos. O draft anterior e os resultados históricos permanecem intactos.

## Comparações concluídas

As duas modalidades principais são EEG observado versus EMG e EMG A versus EMG B. O proxy cortical limpo versus EMG é uma comparação secundária para examinar o fundo EEG. No EEG-EMG, somente o EMG é retificado. No EMG-EMG, comparamos interferência/interferência e retificado/retificado. Os resultados são coerências ordinárias entre sinais observados, não a coerência parcial contra uma fonte latente do benchmark anterior.

Mantivemos Morlet 6, dj 1/8, Fourier com segmentos Hann de 1 s, filtro EMG 5-180 Hz e janelas úteis 4,5/9/18/48/108 s. Os segmentos são aninhados em 120 s, não simulações independentes por duração. Em 4,5 s, o segmento final de 1 s sobrepõe 0,5 s ao anterior. A área gaussiana calibrada é a medida principal de área; Ucal uniforme e AR1/30 são sensibilidades somente em 9 s nas duas modalidades principais. Não repetimos AR1/300 ou AR1 nas janelas longas nesta etapa.

Todos os métodos usam mudanças de resumos brutos pareados. Esta definição difere do antigo escore relativo às 29 fontes cruzadas; os resultados não são intercambiáveis. A associação é a diferença entre o par de intenção compartilhada e um par com intenção independente, com doador exclusivo por semente. Não é um teste de direção causal EEG para músculo.

## Leitura dos principais achados

No EEG observado, Fourier detectou a redução beta de 5% em 18 s e de 2,5% em 48/108 s, usando EMG de interferência. A área calibrada não detectou as reduções pequenas nesse braço. No EMG-EMG, a área detectou 2,5% em alfa em 48/108 s, com resposta padronizada maior que a média wavelet nesses dois contrastes diretos corrigidos; não houve vantagem demonstrada sobre Fourier. Nenhum contraste corrigido de associação ou redução apareceu no retificado das duas modalidades principais.

A ausência de fundo no proxy cortical acompanhou mais detecções do que o EEG observado, mas não foi feito teste direto entre esses braços. O padrão é compatível com influência da observação EEG e não identifica por si só uma falha da geração neural. A calibração nula gaussiana ficou aproximadamente em 4% a 6,5% nos pares sem intenção comum, enquanto o AR1 marcou frações maiores de pixels. Os resultados preservam essas limitações sem reajustar parâmetros.

## Resultados por modalidade e método

Cada célula abaixo conta contrastes de coorte após uma única correção Holm1152, não pessoas, pixels ou simulações independentes dentro da janela. Associação contém 20 testes por método/modalidade, redução 40 e zero 20. A tabela agrega bandas, durações e tipos de EMG; a matriz completa está no CSV.

| Modalidade | Método | Associação: rejeições/testes | Redução: rejeições/testes | Zero: rejeições/testes |
| --- | --- | --- | --- | --- |
| EEG_EMG | Fourier | 4/20 | 5/40 | 0/20 |
| EEG_EMG | wavelet_mean | 2/20 | 0/40 | 0/20 |
| EEG_EMG | area_calibrated | 2/20 | 0/40 | 0/20 |
| EMG_EMG | Fourier | 9/20 | 6/40 | 0/20 |
| EMG_EMG | wavelet_mean | 10/20 | 3/40 | 0/20 |
| EMG_EMG | area_calibrated | 10/20 | 8/40 | 0/20 |
| EEGclean_EMG | Fourier | 12/20 | 7/40 | 0/20 |
| EEGclean_EMG | wavelet_mean | 10/20 | 10/40 | 0/20 |
| EEGclean_EMG | area_calibrated | 10/20 | 7/40 | 0/20 |

## Menor redução detectada na grade

| Modalidade | Banda | Tempo útil (s) | EMG | Fourier | Média wavelet | Área calibrada |
| --- | --- | --- | --- | --- | --- | --- |
| EEG_EMG | alpha | 4.5 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 4.5 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 9 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 9 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 18 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 18 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 48 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 48 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 108 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | alpha | 108 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 4.5 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 4.5 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 9 | interference | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 9 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 18 | interference | 5% | não detectada | não detectada |
| EEG_EMG | beta | 18 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 48 | interference | 2.5% | não detectada | não detectada |
| EEG_EMG | beta | 48 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | beta | 108 | interference | 2.5% | não detectada | não detectada |
| EEG_EMG | beta | 108 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 4.5 | interference | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 4.5 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 9 | interference | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 9 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 18 | interference | não detectada | 5% | 5% |
| EMG_EMG | alpha | 18 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 48 | interference | 5% | 5% | 2.5% |
| EMG_EMG | alpha | 48 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | alpha | 108 | interference | 5% | 5% | 2.5% |
| EMG_EMG | alpha | 108 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 4.5 | interference | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 4.5 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 9 | interference | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 9 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 18 | interference | 5% | não detectada | não detectada |
| EMG_EMG | beta | 18 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 48 | interference | 5% | não detectada | 5% |
| EMG_EMG | beta | 48 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | beta | 108 | interference | 2.5% | não detectada | 2.5% |
| EMG_EMG | beta | 108 | rectified | não detectada | não detectada | não detectada |

As reduções são de amplitude: 2,5% ou 5%. A ausência de rejeição não demonstra ausência de efeito, equivalência ou limite fisiológico absoluto. A diferença entre significativo e não significativo não é prova de diferença entre métodos. Os contrastes diretos corrigidos estão em `ALL_1152_TESTS.csv`, com direção e intervalos. As amplitudes padronizadas dividem mudanças por desvios-padrão de calibração específicos da janela e não são poder estatístico incondicional.

## Controles e interpretação do limiar

No conjunto completo houve 0/196 rejeições corrigidas no controle de redução zero e 21/196 nominais. Zero significa entrada sem atenuação com novas realizações privadas, não ausência de entrada comum. Não converter essas contagens em garantia universal de erro.

Cobertura local de pixels em pares com intenções independentes:

| Modalidade | Área | Cobertura | Janelas |
| --- | --- | --- | --- |
| EEG_EMG | area_calibrated | 3.74 a 6.13% | todas |
| EEG_EMG | Ucal1000 | 4.62 a 5.00% | 9 s |
| EEG_EMG | Uar1_30 | 28.88 a 42.15% | 9 s |
| EMG_EMG | area_calibrated | 4.22 a 6.54% | todas |
| EMG_EMG | Ucal1000 | 4.62 a 5.13% | 9 s |
| EMG_EMG | Uar1_30 | 40.90 a 54.15% | 9 s |

A área é contagem de escalas significativas por instante; só vira fração de pixels depois da divisão pelo número de escalas selecionadas. O limiar calibrado vem do percentil 95 de pixels de seis pareamentos cruzados de apenas três sementes CAL. Os seis pares não são seis observações independentes. A transferência desse limiar é verificada nos doadores; não se garante cobertura exatamente 5% em qualquer conjunto.

O AR1 fornecido usa percentil 95 das medianas temporais de 30 mapas por escala. Isso é uma estatística de medianas de mapas, não um quantil local de pixels. Há 10 nulos adicionais para verificar a cobertura por ajuste. Foram 30.240 pares nulos de treinamento e 10.080 de checagem. Todos os limiares foram recalculados para as novas modalidades, sem transportar cortes fonte-EMG. Uma área maior não demonstra maior sensibilidade com erro igualado.

## O que o modelo representa

Os dois pools têm 72 unidades e parâmetros c216 idênticos, nível externo 4,099447202166065 e ruídos privados independentes. Compartilham o comando e os parâmetros do observador físico. Não há sobreposição de unidades ou diafonia implementada. Portanto, são agonistas idealizados, sem geometria muscular específica, diferenças de ganho/delays entre ramos ou componente de ruído comum adicional após a ramificação. A variação dos ramos desta etapa vem dos ruídos privados do pool. Não chamar esse caso de anatomia bilateral validada ou de calibração humana por MVC.

O EEG usa a hipótese histórica de soma/dendrito passivos acionados por E/I de M1 e a projeção escalar C3/CAR. Os pesos B_1 de fonte, fundo 1/f e alfa foram transferidos sem ajuste. É uma extensão para 120 s e c216, não nova validação fisiológica do EEG. PMRF chega ao músculo pelo comando, mas não foi criado um gerador PMRF de escalpo. O braço cortical limpo permite comparar os padrões sem o fundo, porém não há um teste direto formal entre modalidades nesta família.

A intervenção é linear por banda sobre o comando e o proxy cortical, mantendo as suas normalizações basais e o fundo. Não altera as equações ou constantes M1/PMRF e não resolve uma nova rede cortical para cada ganho. Os espectros indicam a potência disponível em alfa/beta e nos bins de 15 e 20 Hz; não foram introduzidos ou variados tons puros. Ausência de conteúdo em uma frequência não deve ser interpretada como falha do método em detectar um estímulo que não foi produzido.

## Limites estatísticos e uso no artigo

Trinta sementes são unidades computacionais, não participantes. Foram reutilizadas as sementes da etapa anterior; este seguimento não é uma replicação inteiramente independente da seleção histórica do modelo. As inferências de sinais exatos pressupõem simetria conjunta dos efeitos. Os intervalos bootstrap 5000 são pontuais, condicionais à calibração, e não integram sua incerteza. Janelas e métricas correlacionadas não aumentam o N.

Esta etapa tem uma família própria de 1152 testes. Não juntar famílias históricas como se toda a pesquisa tivesse um único controle global de 5%. A prioridade editorial da área calibrada foi confirmada pelo autor depois da comparação AR1 anterior; não descrevê-la como decisão prospectiva anterior àquele resultado. Na presente etapa o protocolo foi selado antes dos resultados novos.

O draft Methods/Results v0.2 incorpora as modalidades separadamente, preservando os achados que não sustentam a hipótese de maior sensibilidade. Não selecionar somente as condições favoráveis. Força/MVC permanece experimental e HP250 permanece excluído. A coerência sintética não demonstra identificação anatômica, direção causal humana, adequação universal de durações ou validade integral da cadeia cérebro-força.

## Arquivos

`EVIDENCE_LEDGER.json` contém os números que podem entrar no draft; `VERIFICATION.json` contém a auditoria. As seis figuras mostram sinais, espectros, associação, redução, cobertura nula e mudanças padronizadas. `replay_results.py` reproduz os 1.152 testes somente com NumPy e os resultados salvos; `README.md` distingue replay e reexecução neural. Arquivos completos sintéticos ficam nas pastas `sources/` e `poolB/` do projeto local; o ZIP de resultados contém apenas as entradas derivadas necessárias ao replay e às figuras.
