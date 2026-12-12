// Adapter for the installed TBtools-II public Java classes. No TBtools binaries included.
import biocjava.bioDoer.JJplot2Toolkit.WonderfulVenn.GetOverlapSets;
import biocjava.bioDoer.Table.TableRowManipulator;
import java.io.*;
import java.nio.file.*;
import java.util.*;
public class TBCompare {
    public static void main(String[] args) throws Exception {
        Path dir = Paths.get(args[0]);
        if (args[1].equals("join")) {
            for (String f: new String[]{"counts_matrix.tsv", "deg_results.tsv"}) {
                TableRowManipulator m = new TableRowManipulator();
                m.setInFile(new File(args[2], f));
                m.setOutFile(dir.resolve("tb_"+f).toFile());
                m.setColSep("\t");
                m.setSelectedColumn("0");
                m.setContainHeader(true);
                m.setSelectedMode(TableRowManipulator.SelectedMode.extract);
                m.setCoditionMode(TableRowManipulator.ContionMode.match);
                m.setIdList(new ArrayList<>(Files.readAllLines(dir.resolve("members.txt"))));
                m.setRegex(false);
                m.setCaseSensitive(true);
                m.selectedLines();
            }
        } else {
            HashMap<String,HashSet<String>> sets = new HashMap<>();
            for (String id: new String[]{"A","B"})
                sets.put(id, new HashSet<>(Files.readAllLines(dir.resolve(id+".txt"))));
            GetOverlapSets v = new GetOverlapSets();
            v.setInSetHashMap(sets);
            for (Map.Entry<String,HashSet<String>> e: v.getOverlap().entrySet()) {
                String name = e.getKey().contains(",") ? "AB" : e.getKey();
                Files.write(dir.resolve("tb_"+name+".txt"),new TreeSet<>(e.getValue()));
            }
        }
    }
}
