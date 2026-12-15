import Testing._
import sbt.Keys._
import sbt._
import sbt.io.Path._

import scala.sys.process._

object ContinuousIntegration {
  lazy val ciSettings: Seq[Setting[_]] = List(
    srcCiResources := sourceDirectory.value / "ci" / "resources",
    targetCiResources := target.value / "ci" / "resources",
    renderCiSecretsScript := sourceDirectory.value / "ci" / "bin" / "render_ci_secrets.sh",
    copyCiResources := {
      IO.copyDirectory(srcCiResources.value, targetCiResources.value)
    },
    renderCiResources := {
      minnieKenny.toTask("").value
      copyCiResources.value
      val log = streams.value.log
      val result = List(renderCiSecretsScript.value.getPath, targetCiResources.value.getPath) ! log
      if (result != 0) {
        sys.error(
          "Rendering CI secrets from Google Secret Manager failed. Check the errors above, and that your gcloud " +
            "login can read the secrets in broad-dsde-cromwell-dev."
        )
      }
    }
  )

  def aggregateSettings(rootProject: Project): Seq[Setting[_]] = List(
    // Before compiling, check if the expected projects are aggregated so that they will be compiled-and-tested too.
    Compile / compile := {
      streams.value.log // make sure logger is loaded
      validateAggregatedProjects(rootProject, state.value)
      (Compile / compile).value
    }
  )

  private val copyCiResources: TaskKey[Unit] = taskKey[Unit](s"Copy CI resources.")
  private val renderCiResources: TaskKey[Unit] =
    taskKey[Unit](s"Render CI resources with secrets from Google Secret Manager.")

  private val srcCiResources: SettingKey[File] = settingKey[File]("Source directory for CI resources")
  private val targetCiResources: SettingKey[File] = settingKey[File]("Target directory for CI resources")
  private val renderCiSecretsScript: SettingKey[File] =
    settingKey[File]("Script that renders CI secrets from Google Secret Manager")

  /**
    * For "reasons" these projects are excluded from the root aggregation in build.sbt.
    */
  private val unaggregatedProjects = Map.empty

  /**
    * Get the list of projects defined in build.sbt excluding the passed in root project.
    */
  private def getBuildSbtNames(rootProject: Project, state: State): Set[String] = {
    val extracted = Project.extract(state)
    extracted.structure.units.flatMap { case (_, loadedBuildUnit) =>
      loadedBuildUnit.defined.keys
    }.toSet - rootProject.id
  }

  /**
    * Validates that projects are aggregated.
    */
  private def validateAggregatedProjects(rootProject: Project, state: State): Unit = {
    // Get the list of projects explicitly aggregated
    val projectReferences: Seq[ProjectReference] = rootProject.aggregate
    val localProjectReferences = projectReferences collect { case localProject: LocalProject =>
      localProject
    }
    val aggregatedNames = localProjectReferences.map(_.project).toSet

    val buildSbtNames = getBuildSbtNames(rootProject, state)
    val missingNames = buildSbtNames.diff(aggregatedNames ++ unaggregatedProjects.keySet).toList.sorted
    if (missingNames.nonEmpty) {
      sys.error(s"There are projects defined in build.sbt that are not aggregated: ${missingNames.mkString(", ")}")
    }

    val falseNames = unaggregatedProjects.filterKeys(aggregatedNames.contains)
    if (falseNames.nonEmpty) {
      val reasons = falseNames.map { case (name, reason) => s"  ${name}: ${reason}" }.mkString("\n")
      sys.error(s"There are projects aggregated in build.sbt that shouldn't be:\n$reasons")
    }
  }
}
