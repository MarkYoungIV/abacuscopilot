"""Quotations for the farewell screen.

Each quote is a (chinese, english) pair.  ``random_quote()`` picks one;
``farewell(console)`` prints the quote and the goodbye line.
"""

from __future__ import annotations

import random

_QUOTES: list[tuple[str, str]] = [
    (
        "所有的困难都是暂时的。",
        "All difficulties are temporary.",
    ),
    (
        "当你的才华还撑不起你的野心时，那你就应该静下心来学习。",
        "When your talent cannot yet support your ambition, you should calm down and learn.",
    ),
    (
        "一味退让和一味索取一样，都不得善终。",
        "Endless yielding, like endless taking, comes to no good end.",
    ),
    (
        "最曲折的路有时最简捷。",
        "The most winding road is sometimes the shortest.",
    ),
    (
        "逆境展示奇才，顺境隐没英才。",
        "Adversity reveals genius; prosperity conceals it.",
    ),
    (
        "人生如逆旅，我亦是行人。",
        "Life is like an inn we pass through; I too am but a traveler.",
    ),
    (
        "山桃红花满上头，蜀江春水拍山流。",
        "Red mountain-peach blossoms crown the heights, as the spring waters of the Shu River lap against the hills.",
    ),
    (
        "他年我若为青帝，报与桃花一处开。",
        "If one day I become the Lord of Spring, I will let the peach blossoms all bloom together.",
    ),
    (
        "多算胜，少算不胜，而况于无算乎。",
        "With much calculation one wins; with little one loses — how much more so with none at all.",
    ),
    (
        "星星之火，可以燎原。",
        "A single spark can start a prairie fire.",
    ),
    (
        "一切反动派都是纸老虎。",
        "All reactionaries are paper tigers.",
    ),
    (
        "为人民服务。",
        "Serve the people.",
    ),
    (
        "世界是你们的，也是我们的，但是归根结底是你们的。",
        "The world is yours, as well as ours, but in the last analysis, it is yours.",
    ),
    (
        "实践是检验真理的唯一标准。",
        "Practice is the sole criterion for testing truth.",
    ),
    (
        "没有调查，就没有发言权。",
        "No investigation, no right to speak.",
    ),
    (
        "自己动手，丰衣足食。",
        "Do it yourself, and you'll have ample food and clothing.",
    ),
    (
        "人不犯我，我不犯人；人若犯我，我必犯人。",
        "We will not attack unless we are attacked; if we are attacked, we will certainly counter-attack.",
    ),
    (
        "一万年太久，只争朝夕。",
        "Ten thousand years are too long — seize the day, seize the hour.",
    ),
    (
        "下定决心，不怕牺牲，排除万难，去争取胜利。",
        "Be resolute, fear no sacrifice, and surmount every difficulty to win victory.",
    ),
    (
        "世上无难事，只要肯登攀。",
        "Nothing is hard in this world if you dare to scale the heights.",
    ),
    (
        "虚心使人进步，骄傲使人落后。",
        "Modesty helps one go forward, whereas conceit makes one lag behind.",
    ),
    (
        "多少事，从来急；天地转，光阴迫。",
        "So many deeds cry out to be done, and always urgently; the world rolls on, time presses.",
    ),
    (
        "雄关漫道真如铁，而今迈步从头越。",
        "The strong pass is a wall of iron, yet with firm strides we are crossing its summit.",
    ),
    (
        "东方不亮西方亮，黑了南方有北方。",
        "When it is dark in the east, it is light in the west; when things are dark in the south there is still light in the north.",
    ),
    (
        "军民团结如一人，试看天下谁能敌。",
        "If the army and the people are united as one, who in the world can match them?",
    ),
    (
        "自力更生，艰苦奋斗。",
        "Self-reliance and hard struggle.",
    ),
    (
        "团结就是力量。",
        "Unity is strength.",
    ),
    (
        "真理有时候在少数人手里。",
        "Truth is sometimes in the hands of a minority.",
    ),
    (
        "不怕慢，就怕站。",
        "Don't be afraid of going slowly; be afraid of standing still.",
    ),
    (
        "情况是在不断的变化，要使自己的思想适应新的情况，就得学习。",
        "Conditions are constantly changing; to adapt your thinking to new conditions, you must study.",
    ),
    (
        "把别人的经验变成自己的，他的本事就大了。",
        "He who makes others' experience his own is truly capable.",
    ),
    (
        "道路是曲折的，前途是光明的。",
        "The road is tortuous, but the future is bright.",
    ),
    (
        "革命不是请客吃饭。",
        "Revolution is not a dinner party.",
    ),
    (
        "全心全意为人民服务。",
        "Serve the people wholeheartedly.",
    ),
    (
        "一切从实际出发。",
        "Proceed from actual facts in everything.",
    ),
    (
        "不但要团结和自己意见相同的人，而且要善于团结那些和自己意见不同的人。",
        "Not only unite with those who share your views, but also be good at uniting with those who disagree with you.",
    ),
    (
        "一切从人民的利益出发。",
        "Proceed in all things from the interests of the people.",
    ),
    (
        "不懂就是不懂，不要装懂。",
        "If you don't understand, you don't understand — don't pretend to understand.",
    ),
    (
        "看事情要看本质。",
        "Look at the essence of things.",
    ),
    (
        "人民，只有人民，才是创造世界历史的动力。",
        "The people, and the people alone, are the motive force in the making of world history.",
    ),
    (
        "我们应该谦虚谨慎，戒骄戒躁。",
        "We should be modest and prudent, guard against arrogance and rashness.",
    ),
    (
        "任何困难都难不倒英雄的中国人民。",
        "No difficulty can daunt the heroic Chinese people.",
    ),
    (
        "天若有情天亦老，人间正道是沧桑。",
        "If heaven has feelings, heaven too will grow old; the right way on earth is through the changes of the world.",
    ),
    (
        "宜将剩勇追穷寇，不可沽名学霸王。",
        "With power and to spare we must pursue the fleeing foe, and not ape Xiang Yu the conqueror seeking idle fame.",
    ),
    (
        "春风杨柳万千条，六亿神州尽舜尧。",
        "Spring winds move willow wands, in countless tufts; six hundred million in this land all equal Shun and Yao.",
    ),
    (
        "冷眼向洋看世界，热风吹雨洒江天。",
        "With a cold eye I survey the world beyond the seas; a hot wind sprinkles rain on the river and the sky.",
    ),
    (
        "坐地日行八万里，巡天遥看一千河。",
        "Sitting on earth, I travel eighty thousand li a day; surveying the sky, I see a thousand Milky Ways from afar.",
    ),
    (
        "不管风吹浪打，胜似闲庭信步。",
        "Let the wind blow and the waves beat — better far than idly strolling in a courtyard.",
    ),
    (
        "数风流人物，还看今朝。",
        "For truly great men, look to this very age.",
    ),
    (
        "问苍茫大地，谁主沉浮？",
        "I ask, on this vast boundless land, who decides the rise and fall?",
    ),
    (
        "恰同学少年，风华正茂。",
        "Young we were, schoolmates, at life's full flowering.",
    ),
    (
        "书生意气，挥斥方遒。",
        "Filled with student enthusiasm, boldly we cast all restraints aside.",
    ),
    (
        "红军不怕远征难，万水千山只等闲。",
        "The Red Army fears not the trials of the Long March, holding light ten thousand crags and torrents.",
    ),
    (
        "更喜岷山千里雪，三军过后尽开颜。",
        "Glad are we that the Min Mountains are capped with thousand-li snow; after the three armies cross, every face beams with joy.",
    ),
    (
        "看万山红遍，层林尽染。",
        "I see hills on hills all in red, and wood on wood in a deep dye.",
    ),
    (
        "怅寥廓，问苍茫大地，谁主沉浮？",
        "Saddened by the vastness, I ask the great earth and the boundless blue: who decides the rise and fall?",
    ),
    (
        "为有牺牲多壮志，敢教日月换新天。",
        "Bitter sacrifice strengthens bold resolve, which dares to make sun and moon shine in new skies.",
    ),
    (
        "独有英雄驱虎豹，更无豪杰怕熊罴。",
        "Only heroes can drive away tigers and leopards; no brave men fear bears.",
    ),
    (
        "四海翻腾云水怒，五洲震荡风雷激。",
        "The four seas are churning with angry clouds and waters; the five continents are shaking with storm and thunder.",
    ),
    (
        "金猴奋起千钧棒，玉宇澄清万里埃。",
        "The Golden Monkey raises his massive cudgel, and the jade-like heavens are cleared of dust for ten thousand li.",
    ),
    (
        "梅花欢喜漫天雪，冻死苍蝇未足奇。",
        "The plum blossom welcomes the whirling snow; it is no wonder that flies freeze to death.",
    ),
    (
        "群众是真正的英雄。",
        "The masses are the real heroes.",
    ),
    (
        "知识的问题是一个科学问题，来不得半点虚伪和骄傲。",
        "Knowledge is a matter of science, and no dishonesty or conceit whatsoever is permissible.",
    ),
    (
        "感觉到的东西，我们不能立刻理解它，只有理解了的东西才更深刻地感觉它。",
        "What we sense we cannot immediately understand; only what we understand can we more deeply sense.",
    ),
    (
        "矛盾存在于一切事物的发展过程中。",
        "Contradiction exists in the process of development of all things.",
    ),
    (
        "外因是变化的条件，内因是变化的根据。",
        "External causes are the condition of change; internal causes are the basis of change.",
    ),
    (
        "物质可以变成精神，精神可以变成物质。",
        "Matter can be transformed into spirit, and spirit into matter.",
    ),
    (
        "世界上怕就怕“认真”二字。",
        "What the world fears most is the word 'seriousness'.",
    ),
    (
        "人类的历史，就是一个不断地从必然王国向自由王国发展的历史。",
        "The history of mankind is one of continuous development from the realm of necessity to the realm of freedom.",
    ),
    (
        "青年是整个社会力量中最积极最有生气的力量。",
        "Young people are the most active and vital force in society.",
    ),
    (
        "你们青年人朝气蓬勃，正在兴旺时期，好像早晨八九点钟的太阳。",
        "You young people, full of vigor and vitality, are in the bloom of life, like the sun at eight or nine in the morning.",
    ),
    (
        "没有文化的军队是愚蠢的军队。",
        "An army without culture is a stupid army.",
    ),
    (
        "读书是学习，使用也是学习，而且是更重要的学习。",
        "Reading is learning, but applying is also learning, and indeed the more important kind.",
    ),
    (
        "凡事预则立，不预则废。",
        "Preparedness ensures success; unpreparedness spells failure.",
    ),
    (
        "错误常常是正确的先导。",
        "Error is often the precursor of what is correct.",
    ),
    (
        "茫茫九派流中国，沉沉一线穿南北。",
        "Wide, wide flow the nine streams through the land; dark, dark threads the line from south to north.",
    ),
    (
        "命令昨颁，十万工农下吉安。",
        "The order was issued yesterday: a hundred thousand workers and peasants march on Ji'an.",
    ),
    (
        "唤起工农千百万，同心干，不周山下红旗乱。",
        "Rousing millions of workers and peasants to strive as one, beneath Mount Buzhou the red flags riot.",
    ),
    (
        "装点此关山，今朝更好看。",
        "Adorning these passes and mountains, they look lovelier still today.",
    ),
    (
        "踏遍青山人未老，风景这边独好。",
        "Having crossed all the green hills, one is not yet old; the scenery here is beyond compare.",
    ),
    (
        "不到长城非好汉，屈指行程二万。",
        "If we fail to reach the Great Wall we are not true men; we have already counted twenty thousand li.",
    ),
    (
        "俱往矣，数风流人物，还看今朝。",
        "All are past and gone; for truly great men, look to this age alone.",
    ),
    (
        "昨日文小姐，今日武将军。",
        "Yesterday a refined young lady, today a martial general.",
    ),
    (
        "戎衣犹铁甲，须眉等银冰。",
        "The battle dress is still like iron armour; brows and beard are like silver ice.",
    ),
    (
        "满宇频翘望，凯歌奏边城。",
        "All under heaven look up in eager hope, as songs of triumph sound at the frontier town.",
    ),
    (
        "风樯动，龟蛇静，起宏图。",
        "Sails move in the wind; Tortoise and Snake hills are still; a grand plan takes shape.",
    ),
    (
        "无限风光在险峰。",
        "The boundless, magnificent view is found on the perilous peak.",
    ),
    (
        "可上九天揽月，可下五洋捉鳖，谈笑凯歌还。",
        "We can clasp the moon in the ninth heaven and seize turtles deep down in the five seas; we'll return amid triumphant song and laughter.",
    ),
    (
        "在敌人十分起劲，自己十分困难的时候，正是敌人开始不利，自己开始有利的时候。",
        "Just when the enemy is most eager and we face our greatest difficulties, the tide begins to turn against them and in our favor.",
    ),
    (
        "自信人生两百年，会当击水三千里。",
        "Confident I shall live two hundred years, I shall surely swim three thousand li.",
    ),
    (
        "嗯。当这天空中出现乌云的时候，我们就指出：这不过是暂时的现象，黑暗即将过去，曙光即在前头。",
        "Well. When dark clouds gather in the sky, we point out that they are only temporary. The darkness will soon pass, and dawn is just ahead.",
    ),
    (
        "我有个原则，遇事不怒，基本吃素，多多散步，劳逸适度。",
        "I have a rule for living. Stay calm when trouble comes, eat mostly vegetarian food, walk often, and balance work with rest.",
    ),
    (
        "下定决心，不怕牺牲，排除万难，去争取胜利。道路是曲折的，但前途是光明的。",
        "Be resolute, fear no sacrifice, and overcome every difficulty to win victory. The road twists and turns, but the future is bright.",
    ),
    (
        "一个矛盾克服了，又一个矛盾产生了，在任何时间、任何地方、任何人身上总是有矛盾存在的，没有矛盾就没有世界。",
        "As soon as one contradiction is overcome, another arises. Contradictions exist at all times, in all places, and in everyone. Without contradictions there would be no world.",
    ),
    (
        "斗争失败，再斗争，再失败，再斗争，直至胜利。",
        "Fight and fail, fight again and fail again, fight on until victory.",
    ),
    (
        "世界上没有天生的才，只有刻苦学习和锻炼。",
        "No one is born with talent. It comes only through hard study and practice.",
    ),
    (
        "自己动手，丰衣足食，自力更生，艰苦奋斗。",
        "With our own hands we can produce ample food and clothing. Rely on our own efforts and persevere through hardship.",
    ),
    (
        "此处失败，彼处胜利，东方不亮西方亮，黑了南方又北方，我们总有道路。",
        "We may lose here and win there. If the east is dark, the west is bright. If darkness falls in the south, there is still the north. We always have a way forward.",
    ),
    (
        "世界上有好的东西，也有坏的东西，自古以来是这样，一万年以后也是这样。",
        "There are good things in the world and bad ones too. So it has been since ancient times, and so it will be ten thousand years from now.",
    ),
    (
        "世界上的事情都是这样，钟不敲是不响的，桌子不搬是不走的。",
        "Everything in the world works this way. A bell will not ring unless you strike it, and a table will stay where it is unless you move it.",
    ),
    (
        "斗争是团结的手段，团结是斗争的目标，以斗争求团结则团结存，以退让求团结则团结亡。",
        "Struggle is the means to unity, and unity is the goal of struggle. Seek unity through struggle and it endures. Seek it through concessions and it perishes.",
    ),
    (
        "广阔天地，大有作为。",
        "In this vast world, there is much we can achieve.",
    ),
    (
        "打得赢就打，打不赢就走。",
        "Fight when we can win, withdraw when we cannot.",
    ),
    (
        "丢掉幻想，准备斗争，星星之火，可以燎原。",
        "Cast away illusions and prepare for struggle. A single spark can set the prairie ablaze.",
    ),
    (
        "一件事不做则已，做则必做到底，做到最后胜利。",
        "Once we take something on, we must see it through to the end, to final victory.",
    ),
    (
        "小同学，你不必事事都追求完美，也不必每一步都稳如泰山呐。愿你选得坦荡，走得坚定。如果选错了，就及时地回头，如果选对了，你就勇敢地奔赴！加油！",
        "My young friend, you don't have to strive for perfection in everything or be rock-steady with every step. "
        "May you choose with an open heart and walk with firm resolve. If you choose the wrong path, turn back in time. "
        "If you choose the right one, follow it boldly! You've got this!",
    ),
    (
        "年轻人，你的职责是平整土地，而非焦虑时光。你做三四月的事，在八九月自有答案。",
        "Young friend, your job is to prepare the soil, not to worry about time passing. "
        "Do the work of March and April, and August and September will bring their own answers.",
    ),
    (
        "你不必光芒万丈，但始终温暖有光。",
        "You don't have to dazzle. Just keep shining with a warm, steady light.",
    ),
    (
        "小同学，他们都想看你输啊。都想看你垮，都想看你翻不了身呐。可是人家越是看不起你，你就越是要争气。你可以输给任何人，但是绝不能输给自己。当所有人都想看你出丑的时候，那正是你必须站起来的理由啊。加油！",
        "My young friend, they all want to see you lose. "
        "They want to see you fall apart and never get back on your feet. "
        "But the more they look down on you, the more determined you should be to prove them wrong. "
        "You can lose to anyone, but never let yourself be the one who defeats you. "
        "When everyone wants to see you make a fool of yourself, that's exactly why you have to stand up. You've got this!",
    ),
]


def random_quote() -> tuple[str, str]:
    """Return a random (chinese, english) quote pair."""
    return random.choice(_QUOTES)


def farewell(console) -> None:
    """Print a random Mao quote followed by the goodbye line."""
    cn, en = random_quote()
    console.print()
    console.print(f"  [dim italic]{cn}[/dim italic]")
    console.print(f"  [dim italic]{en}[/dim italic]")
    console.print()
    console.print("[yellow]Goodbye! 再见！[/yellow]")
